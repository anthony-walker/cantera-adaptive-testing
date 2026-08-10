# Surf-chem paper — full audit, 2026-08-10

**Scope.** `walker-thesis/surf-chem-paper/surf-chem-paper.tex` + `content.tex` (uncommitted working tree, 28 pp) audited
against the ct-dev campaign data in `cantera-adaptive-testing/scripts/surf-journal/` (Cantera 4.0.0a2, commit `9fade70c7`).
Method: 7 parallel dimension auditors, each finding re-derived from primary sources by an independent adversarial verifier
(14 agents total). Ground truth throughout is the campaign YAML/JSON data, the generator/driver code, the mechanism files,
and the Cantera source — never a session summary. Line numbers refer to `content.tex` unless marked otherwise.

**Totals: 94 findings** (14 critical, 20 major, 39 minor,
21 notes) **and 147 claims verified correct.** Verifier verdicts: every finding CONFIRMED except the
ADJUSTED ones noted inline (adjustments are to details, not substance; nothing was REFUTED). Several findings were
discovered independently by two or three agents — see the duplicate map at the end; the distinct-issue count is lower
than the raw total.

---

## Executive summary — what to fix first

1. **Two figure-generator bugs (code fixes + regeneration needed).**
   `performance.py:plot_box_threshold` matches preconditioned runs to mass baselines **by species count**, and A2 and C5
   both have 130 total species — so the two boxes at x=130 in fig:total_bw each pool 38 cross-model ratios. The
   contamination pulls A2's median from **0.935 (below parity) to 1.384**, concealing the fact that thresholding is
   decisive for A2, not just for hydrogen (WSR-04/FIG-01). Separately, `showfliers=False` hides H2's unthresholded
   0.144 point — the very outlier the text calls "decisive" (FIG-12). Fix the matching key, regenerate, re-derive the
   13.8% statistic and the sec:ta prose from the corrected boxes.

2. **The undisclosed best-of-19-thresholds basis.** Every preconditioned point in fig:clocktime and both speed-up
   figures is the per-model **minimum runtime over all 19 threshold variants** (`wsr_figures.py:_load`), and neither text
   nor captions say so. The "0.93 to 52" range, the 15–64-species break-even bracket, and the abstract's "slowed by 7%"
   all rest on it; at threshold 0 the range is 0.144–45.6 and A2 sits at 0.72 (WSR-03/FIG-05, WSR-08). One disclosure
   sentence in sec:perf plus a qualifier in the abstract largely repairs this.

3. **Thresholding section vs its own data.** "The choice of threshold never changes whether the method is beneficial"
   is false — A2 flips (10/19 variants below 1.0) and JetA dips to 0.885 (WSR-02/FIG-02). "The default … without
   thresholding was the best option in most cases" is false — threshold 0 is fastest for **zero of 15 models**, and by
   >10% margin for 8 (WSR-06). And the section's causal story ("improves sparsity") cannot operate on the shipped
   implementation: pruning zeroes values **in place**, the stored structure and the ILUT fill budget never change, and
   the fill-factor guard bug pins fill factor at Eigen's default 10 — any real effect is value-mediated (MATH-THRESH-MECH,
   verified in the Cantera source). The A2/A3/C1/C5 threshold study announced at lines 609–611 never appears (WSR-13).

4. **Stale or wrong numbers that survived the re-baseline.**
   - Conclusions still say approximation tuning is worth "~5%"; the body says 19/41/64% (RA-1) — **and the 41% for C5
     is itself wrong: 62% under the formula that produces the other two** (RA-2).
   - κ(A) is defined as ||A||₂ **/** ||A⁻¹||₂; the correct definition is the product (RA-3/MATH-COND-DEF).
   - **Five Table 1 rows carry filename counts, not file contents**: Hydrogen 29→28, GRI 55→53, JetA-NOx 203→201,
     2-Butanone 1803→1802, n-Hexadecane 13341→13339 (T1-01…05). The in-text totals (15/42 smallest, 7182/38348 largest,
     64-species GRI+Pt) are all consistent with the *corrected* counts — the table rows are the outliers.
   - "Sparsity … unchanged to within a tenth of a percentage point" is off by up to 16.7 pp for the small models (WSR-01).
   - "2.5–3.0 times fewer steps … regardless of model": actual ratios 1.77–2.84 (perf campaign) and 1.91–2.29 (sec:ra
     campaign) (WSR-07/RA-8).
   - The dense N=10 run did not end at 22.6 h / 4002 steps / 0.84 ms — the log continues to **33.0 h / 5802 steps /
     5.78 ms**; the quoted numbers are a periodic checkpoint (EGR-4). "Did not finish" remains true.
   - The rank-correlation band "−0.30 to +0.27" is not reproducible; several recorded quantities reach |ρ|≈0.65–0.78
     against the surface gain (WSR-05).

5. **Configuration/description mismatches.** fig:wsr shows the *closed constant-volume* harness problem while the text
   describes a flow-through system and all performance data come from the flow-through `plug_flow_reactor` problem
   (FIG-03). The fixed-step probe ran the uniform-hot, wall-cooled network, not the cold-downstream adiabatic light-off
   configuration described in Test Problems (EGR-3). "Every reported clocktime is the mean of five repeats" is true for
   all 600 WSR cells but false for every network number — those are single, partially core-contended runs (EGR-1).
   The fourth connector ablation level is a structural no-op on constant-pressure reactors — zero added Jacobian
   entries, bit-identical steps in all 36 cells (CONN-1).

6. **What held up.** All headline numbers reproduce exactly on their stated basis: 0.93–52× (0.934–51.952), 0.91–44.5
   gas-only, isobutene 3.6→11.0, MD-blend 30.3→52.0, medians 2.18/1.63, 1.28/1.17, 1.46/1.13, 1.30, ρ = 0.83/0.77/0.94,
   9.638→491.848 per-step ratio, 73 min / 17102 steps, ~4-order simulated-time gap, connector bounds 2.48%/2.64%/3.57%,
   IsoOctane ×10.00, butane 28%-faster–16%-slower. All 16 referenced figures are byte-identical to fresh ct-dev generator
   output except the two known fork-era Butane contours. Bibliography is sound (56/56 keys resolve; mechanism sources
   verified from file headers, two citation swaps suggested). The derivation algebra checks out, and the recent
   uncommitted derivation fixes landed correctly.

---

## Critical findings

### WSR performance & thresholding (perf_ctdev / perf_ctdev_nosurf)

**WSR-01** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:482`

- **Claim:** "the sparsity of the preconditioner is unchanged to within a tenth of a percentage point when the surface is attached" — contradicted by the campaign data for roughly half the model set.
- **Evidence:** Recomputed sparsity = 1 - nonzero_elements/total_elements from perf_ctdev.yaml vs perf_ctdev_nosurf.yaml (plug_flow_reactor, threshold 0ep00): Hydrogen 46.48% vs 29.75% (+16.73 pp; nnz 137/256 vs 85/121), GRI +10.87 pp, A2 and C5 +2.91 pp, JetA +1.24 pp, Butane +0.93 pp, TwoButonane +0.46 pp, IsoButene +0.18 pp. Only NHeptane (+0.082 pp) and larger are within 0.1 pp. At each model's best threshold the max diff is 3.05 pp (GRI) and the median |diff| is 0.35 pp. No basis (th0 or best) satisfies the 0.1 pp claim across the set.
- **Recommendation:** Restrict the claim to the large models where it holds (>= ~650 gas species, e.g. 'for the models with the largest gains, within a tenth of a percentage point; up to ~3-17 pp for the smallest'), or drop the quantitative bound. The 'not a sparsity effect' argument still holds for the mid-to-large exemplars cited (isobutene +0.18 pp, methyl-decanoate blend +0.002 pp) but not as a blanket statement.

**WSR-02** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:622`

- **Claim:** "For every model larger than H2, the spread across the full threshold range is small compared to the speed-up itself ... and the choice of threshold never changes whether the method is beneficial" — false for A2 and JetA.
- **Evidence:** From perf_ctdev.yaml (with surface): A2 speed-up spans 0.699 (@1e-06) to 1.413 (@1e-02) across the 19 threshold variants — 10 of 19 variants are below 1.0, the median across thresholds is 0.935, and unthresholded is 0.722 (mass rt 0.5613 s vs 0ep00 rt 0.7775 s). A2's spread is 99% of its unthresholded speed-up, not 'small compared to the speed-up itself'. JetA also dips below parity at one threshold (0.885 @1e-09) against 2.144 unthresholded. Threshold choice therefore flips A2 (and marginally JetA) between beneficial and not.
- **Recommendation:** Rewrite: A2 is a second exception (threshold choice is decisive for it too), or scope the claim to models above ~200 species minus JetA's 1e-09 dip. Also update Conclusions line 677 ('decisive for only the smallest model'). Note this A2 behavior is invisible in fig:total_bw because of the box-merging bug (WSR-05).

### Gas-phase approximations, sec:ra (approx_ctdev)

**RA-1** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:675`

- **Claim:** Conclusions state that tuning the gas-phase preconditioner approximations 'improved performance by up to approximately 5%', which contradicts both the body (line 456: 19%/41%/64%) and the source data.
- **Evidence:** From approx_ctdev.yaml (well_stirred_reactor, speedup = mass runtime / case runtime): per-model (max-min)/min spread across the four approximation cases is A2 19.5% (1.0744->1.2840), A3 16.9% (1.0816->1.2639), C1 64.3% (0.4909->0.8066), C5 62.1% (1.2898->2.0909). The largest move is ~64%, not ~5%. PAPER_STATUS.md sec 4 (line 102) explicitly lists 'Approximation tuning worth at most ~5%' as a superseded fork-era claim, yet the Conclusions kept it after the body was updated (same failure mode PAPER_STATUS documents for the abstract's 1342x number).
- **Recommendation:** Rewrite the Conclusions sentence to match the re-baselined data, e.g. 'moved speed-up by between roughly 17% and 64% depending on the model', keeping it consistent with the corrected line 456 (see RA-2).

**RA-2** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:456`

- **Claim:** The C5 figure in 'it moves the speed-up by 19% for A2, 41% for C5, and 64% for C1' is wrong: under the formula that reproduces the A2 and C1 numbers, C5 is 62%, not 41%.
- **Evidence:** approx_ctdev.yaml WSR speedups: A2 {base 1.2840, efo 1.2745, etb 1.1022, etb-efo 1.0744}; C1 {0.8066, 0.5685, 0.5068, 0.4909}; C5 {1.4248, 1.4870, 1.2898, 2.0909}. Formula (max-min)/min gives A2 19.5% -> '19' and C1 64.3% -> '64' (matches the paper), but C5 (2.0909-1.2898)/1.2898 = 62.1%. The stated 41% matches (max-efo)/efo = (2.0909-1.4870)/1.4870 = 40.6%, i.e. it was computed against the include-fall-off case instead of the true minimum (include-third-body, 1.2898). PAPER_STATUS.md line 102 carries the same 41% - an error propagated from an intermediate summary, exactly the class PAPER_STATUS warns about. A3, omitted from the sentence, is 16.9% (~17%), presumably dropped as redundant with A2's 19%; stating it would not change the conclusion.
- **Recommendation:** Change 41% to 62% for C5 (and optionally add A3 at ~17% for completeness); correct PAPER_STATUS.md line 102 to stop the error propagating; keep the Conclusions (RA-1) consistent with whichever numbers are used.

**RA-3** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:437`

- **Claim:** The displayed condition-number equation kappa(A) = ||A||_2 / ||A^-1||_2 is mathematically wrong: the 2-norm condition number is the PRODUCT ||A||_2 * ||A^-1||_2 (= sigma_max/sigma_min), and the quotient as written equals sigma_max*sigma_min.
- **Evidence:** The quantity actually plotted is computed in cantera_adaptive_testing/model_base.py:574 as np.linalg.cond(prec_mat), which is ||A||_2 * ||A^-1||_2. Since ||A^-1||_2 = 1/sigma_min, the paper's quotient ||A||_2/||A^-1||_2 = sigma_max*sigma_min, a different (and non-standard) quantity. The qualitative sentence at line 439 ('largest transformation to the inverse of the smallest transformation') carries the same inversion - the correct reading is the ratio of the largest to the smallest singular value.
- **Recommendation:** Replace the fraction with kappa(A) = ||A||_2 ||A^-1||_2 and reword line 439 to 'the ratio of the largest to the smallest transformation caused by matrix-vector multiplication'.

### Figures: provenance, captions, generators

**FIG-01-bw-box-pooling-bug** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:616-617 (fig:total_bw, figures/bw-speedup-performance-well_stirred_reactor.pdf)`

- **Claim:** The thresholding box-whisker figure misplots A2 and C5: performance.py:plot_box_threshold matches preconditioned runs to their mass baseline by species count, and A2 and C5 both have 130 total species, so the two boxes drawn (superimposed) at x=130 each pool all 38 cross-model ratios (A2-mass/C5-precon and C5-mass/A2-precon mixed).
- **Evidence:** Replicated performance.py:306-338 exactly on perf_ctdev.yaml (problem plug_flow_reactor): mass entries at nsp=130 are C5-PlatinumSmall-mass (0.53 s) and A2-PlatinumSmall-mass (0.56 s); each box gets n=38 pooled values. A2 box as plotted: median 1.384, range 0.699-1.462; A2's true 19-value distribution: median 0.935, range 0.699-1.413. C5 as plotted: median 1.315, range dips to 0.664; true C5: median 1.331, range 1.278-1.389 (never below 1). The figure thus shows A2 centered well above break-even when its actual median across thresholds is below 1, and falsely shows C5 dipping to 0.66. Rendered PDF confirms two overlapping boxes at x=130. md5 of paper copy 9ef40672444dffdeeeb618851d6ddf1e == scripts/surf-journal/figures/bw-speedup-perf_ctdev-plug_flow_reactor.pdf.
- **Recommendation:** Fix plot_box_threshold to group by model key (not species count) and regenerate the figure; dodge or offset the two 130-species boxes so both are visible.

**FIG-02-threshold-benefit-claim-contradicted** [ADJUSTED] — `walker-thesis/surf-chem-paper/content.tex:622`

- **Claim:** "For every model larger than H2, the spread across the full threshold range is small compared to the speed-up itself ... and the choice of threshold never changes whether the method is beneficial" is contradicted by the figure's own source data for A2 and JetA.
- **Evidence:** From perf_ctdev.yaml (plug_flow_reactor), speedup = mass runtime / precon runtime over the 19 threshold variants: A2 spans 0.699-1.413 with unthresholded 0.722 (12 of 19 variants below 1; thresholding flips it from slower-than-direct to faster); JetA spans 0.885-2.144 (crosses 1). A2's spread (0.71) is ~99% of its unthresholded speed-up, not small. Note the contaminated box plot of FIG-01 visually hides A2's below-unity median, which may be how the sentence survived.
- **Recommendation:** Rewrite the sentence to exempt A2 and JetA (e.g. "for most models" with the two exceptions stated), or scope it to models above ~300 species where it actually holds.
- **Verifier adjustment:** Core finding confirmed: content.tex:622 is contradicted by perf_ctdev.yaml. A2: unthresholded 0.722, span 0.699-1.413 (best 1.413 at 1e-2) — thresholding flips it from slower to faster; spread 0.714 = 99% of unthresholded speed-up. JetA: unthresholded 2.144, dips to 0.885 at 1e-9 — thresholding can flip it below break-even. Two evidence details to correct: A2 has 10 of 19 variants below 1 (not 12), and JetA's span is 0.885-2.203 (finder's upper 2.144 is the unthresholded value, max is 2.203 at 1e-1). Severity critical stands.

### Table 1, mechanisms, bibliography

**T1-01** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:330`

- **Claim:** Table 1 Hydrogen row states 10 species / 29 reactions.
- **Evidence:** Actual mechanism cantera_adaptive_testing/models/hydrogen-10-28.yaml has 28 gas reactions: ct.Solution(...,'gas') on Cantera 4.0.0a2 gives n_species=10, n_reactions=28; raw YAML 'reactions' list length 28; campaign aggregate scripts/surf-journal/perf_ctdev.yaml records thermo/gas_reactions=28 for every Hydrogen-PlatinumSmall key. The paper's own line 321 ('smallest configuration has 15 species and 42 reactions') is only consistent with 28: 10+5=15 species, 28+14=42 reactions; with 29 it would be 43.
- **Recommendation:** Change 29 to 28 in the Hydrogen row. Line 321's totals (15/42) are already correct and need no change.

**T1-02** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:331`

- **Claim:** Table 1 GRI-Mech 3.0 row states 55 species / 325 reactions.
- **Evidence:** gri-mech-55-325.yaml actually contains 53 species (phase species list and top-level species block both length 53; Cantera n_species=53, n_reactions=325); perf_ctdev.yaml records gas_species=53/gas_reactions=325 for all GRI keys; canonical GRI-Mech 3.0 is 53 species/325 reactions. The paper's own line 491 ('next largest, at 64' total species) equals 53+11 and is only consistent with 53 (55 would give 66). The '55' comes from the stale file name, not the file contents.
- **Recommendation:** Change 55 to 53 in the GRI row.

**T1-03** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:333`

- **Claim:** Table 1 'Jet A with NOx chemistry' row states 203 species / 1589 reactions.
- **Evidence:** jetA-detailed-NOx-203-1589.yaml actually contains 201 species (Cantera n_species=201, n_reactions=1589; raw YAML species block length 201); perf_ctdev.yaml records gas_species=201/gas_reactions=1589 for all JetA-PlatinumSmall keys. The '203' matches only the stale file name.
- **Recommendation:** Change 203 to 201 in the JetA-NOx row.

**T1-04** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:338`

- **Claim:** Table 1 2-Butanone row states 315 species / 1803 reactions.
- **Evidence:** 2-butonane-ch3coch2ch3-315-1803.yaml actually contains 1802 reactions (Cantera n_reactions=1802; raw YAML reactions list length 1802; species=315 correct); perf_ctdev.yaml records gas_reactions=1802 for TwoButonane keys. '1803' matches only the file name.
- **Recommendation:** Change 1803 to 1802 in the 2-Butanone row.

**T1-05** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:343`

- **Claim:** Table 1 n-Hexadecane row states 2115 species / 13341 reactions.
- **Evidence:** nhexadecane-2115-13341.yaml actually contains 13339 reactions (Cantera n_reactions=13339; raw YAML reactions list length 13339; species=2115 correct); the surface variant nhexadecane-pt-2115-13341-24.yaml used in the WSR campaign also has gas 2115/13339; perf_ctdev.yaml records gas_reactions=13339 for NHexadecanePt keys. '13341' matches only the file name.
- **Recommendation:** Change 13341 to 13339 in the n-Hexadecane row.

### Mathematics, internal consistency, editorial

**MATH-COND-DEF** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:437 (prose at 439)`

- **Claim:** The condition number is defined as kappa(A) = ||A||_2 / ||A^{-1}||_2, which is mathematically wrong; the correct definition is the product ||A||_2 * ||A^{-1}||_2 = sigma_max/sigma_min.
- **Evidence:** Since ||A^{-1}||_2 = 1/sigma_min(A), the printed ratio equals sigma_max*sigma_min, not sigma_max/sigma_min. Counterexample: A = diag(10, 0.1) has true kappa = 10/0.1 = 100, but the printed formula gives ||A||/||A^{-1}|| = 10/10 = 1, i.e., 'perfectly conditioned'. Line 439's prose 'a measure of the largest transformation to the inverse of the smallest transformation' describes the same wrong quantity sigma_max/(1/sigma_min) = sigma_max*sigma_min.
- **Recommendation:** Replace with kappa(A) = ||A||_2 ||A^{-1}||_2 = sigma_max(A)/sigma_min(A), and reword line 439 to: 'qualitatively, the ratio of the greatest to the least amplification the matrix applies to a vector under matrix-vector multiplication.'

**CONS-CONCL-5PCT** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:675`

- **Claim:** Conclusions state tuning the gas-phase preconditioner approximations improved performance 'by up to approximately 5%', contradicting the body's own numbers of 19%, 41%, and 64%.
- **Evidence:** content.tex:456 states the choice 'moves the speed-up by 19% for A2, 41% for C5, and 64% for C1, and no single choice is best for all four models', and explicitly says 'The choice is not a minor tuning parameter at this model size'. The conclusion's 5% is stale relative to the re-baselined Section sec:ra (a >12x understatement of the C1 figure). Data-side verification of the 19/41/64 values belongs to another agent; the internal contradiction stands regardless.
- **Recommendation:** Update the conclusion to 'by up to approximately 64% (19-64% across models of this size), depending on the chemical kinetics model...' or equivalent wording matching content.tex:456.

---

## Major findings

### WSR performance & thresholding (perf_ctdev / perf_ctdev_nosurf)

**WSR-03** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:480 (also 470, 481, 484, 491; figures fig:clocktime, fig:wsr_speed_only)`

- **Claim:** All sec:perf speed-ups and clocktimes are per-model BEST-of-19-thresholds values (minimum runtime over 0 and 1e-1..1e-18), and the paper never discloses this basis; the '0.93 to 52' range endpoint 0.93 is hydrogen at its tuned best threshold while sec:ta admits the default (threshold 0) makes hydrogen ~7x slower.
- **Evidence:** wsr_figures.py:_load (lines 84-95) and _load_nosurf (41-48) select best = min(runtime over THRESH_TOKENS) per model; paper figures are md5-identical to the outputs (e.g. speed-up-performance-well_stirred_reactor.pdf = 446b0bafce66d9d986e7f7904550a952 in both trees). Recomputed best-threshold range 0.934-51.952 matches '0.93 to 52'; at threshold 0 the range is 0.144-45.617 and A2 (130 species) sits at 0.722, which would also break the line-491 claim that break-even is bracketed between 15 and 64 species. The 1.63 median precon slowdown factor (line 484) is likewise best-basis (threshold-0 basis gives 1.74). Per line 630 the best threshold is model-specific and not identifiable a priori.
- **Recommendation:** State the basis once in sec:perf (e.g. 'each preconditioned point is the fastest of the 19 thresholds tested; Section sec:ta shows the unthresholded value is within ~14% for the median model but differs sharply for the smallest') or re-plot at threshold 0 and quote both ranges. The crossover-bracket sentence should say the bracket holds at each model's best threshold.

**WSR-04** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:614-619 (fig:total_bw); generator cantera-adaptive-testing/scripts/surf-journal/performance.py:329-336`

- **Claim:** The thresholding box plot merges A2 and C5 (both 130 total species) into cross-contaminated boxes: each 130-species box mixes one model's mass runtime with BOTH models' preconditioned runtimes.
- **Evidence:** plot_box_threshold matches precon entries to mass entries by species count only (nsp == nsp2). perf_ctdev.yaml has A2-PlatinumSmall-mass (0.5613 s) and C5-PlatinumSmall-mass (0.5333 s) both at 130 species, so each box at x=130 holds 38 mixed ratios. Contaminated 'A2' box: median 1.384, range 0.699-1.462; pure A2: median 0.935, range 0.699-1.413. The contamination pulls A2's median from below parity (0.935) to above (1.384), concealing exactly the behavior in WSR-02. Paper figure bw-speedup-performance-well_stirred_reactor.pdf is md5-identical (9ef40672444dffdeeeb618851d6ddf1e) to the plot_box_threshold output bw-speedup-perf_ctdev-plug_flow_reactor.pdf.
- **Recommendation:** Key plot_box_threshold's matching on the case-key model name (e.g. k.rsplit('-',1)[0]) instead of species count, regenerate the figure, and re-derive the 13.8% statistic and the line-622 claims from the corrected per-model boxes.

**WSR-05** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:489`

- **Claim:** "no quantity we recorded, including the condition number, predicts which models gain the most, with rank correlations between -0.30 and +0.27" — not reproducible; several recorded quantities correlate with the surface gain well outside that band under every natural definition tried.
- **Evidence:** Gain defined as speed-up_withSurf / speed-up_noSurf (best-best or th0-th0, 15 models). Quantity levels (with surface, th0) vs gain: condition +0.45..+0.50, l2_norm/fro_norm +0.63..+0.65, max_eigenvalue +0.65, nonlinear_conv_fails +0.53..+0.55, lin_iters +0.43..+0.44. Quantity surf/nosurf factors vs gain: lin_conv_fails -0.75..-0.78, min_eigenvalue +0.54..+0.56, prec_solves -0.38..-0.40, condition -0.31..-0.34. Only the specific quantities discussed in the paragraph (steps, err_test_fails, jac reassemblies, max-eig factors: -0.35..+0.19) sit near the claimed band. The same band appears uncited in PAPER_STATUS.md (line 523), so the status doc inherits rather than validates it.
- **Recommendation:** Recompute with a documented definition of 'gain' and an explicit quantity list, and either narrow the sentence to the quantities actually tested or report the out-of-band correlations (the lin_conv_fails factor at ~-0.78 in particular contradicts 'no quantity predicts').

**WSR-06** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:679`

- **Claim:** Conclusions: "the default generalized approach without thresholding was the best option in most cases" — threshold 0 is the single fastest variant for zero of the 15 models.
- **Evidence:** From perf_ctdev.yaml (with surface): the minimum-runtime variant is a nonzero threshold for all 15 models; a nonzero threshold beats threshold 0 by >10% runtime for 8 of 15 models (A2 95.8%, NHeptane 47.9%, Toluene 34.0%, TwoMethylnonadecanePt 33.2%, MethylDeconateNHeptanePt 13.9%, MethylFiveDeconatePt 12.9%, IsoOctane 10.4%, Hydrogen 547%), and by 2.4-8.1% for the other 7. This also conflicts with sec:perf's own use of best-threshold values as headline numbers (WSR-03).
- **Recommendation:** Reword to what the data support: an a-priori-unknowable threshold offers a modest (median ~14%) further gain, so running unthresholded is a reasonable default — not 'the best option in most cases'.

**WSR-07** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:673`

- **Claim:** Conclusions: "The preconditioned solver consistently required about 2.5-3.0 times fewer steps than the direct solver regardless of model" — the actual with-surface ratios span 1.77-2.84 and the gas-only ratios span 1.28-2.90.
- **Evidence:** steps(mass)/steps(precon, th0) from perf_ctdev.yaml: Hydrogen 1.77, GRI 1.95, IsoOctane 2.22, TwoMethylnonadecanePt 2.46, others 2.51-2.84 (median 2.61). perf_ctdev_nosurf.yaml: GRI 1.28, Hydrogen 1.53, IsoOctane 1.96, up to 2.90 (median 2.24). Also Spearman(step ratio, speed-up) = +0.49, so 'the step count explains none of the variation' is an overstatement, though the magnitude argument (max 3x step ratio vs 52x speed-up spread) stands.
- **Recommendation:** Change to 'about 1.8-3.0 times fewer steps (2.5-3.0 for most models with the surface attached)' and soften 'explains none of' to 'explains little of'. PAPER_STATUS.md section 4 repeats the 2.5-3.0 range and needs the same correction.

**WSR-08** [CONFIRMED] — `walker-thesis/surf-chem-paper/surf-chem-paper.tex:139`

- **Claim:** Abstract: "the smallest model tested is slowed by 7%" states the tuned best-threshold outcome as the plain result; at the method's default (no thresholding) the smallest model is ~7-fold slower, not 7% slower.
- **Evidence:** Hydrogen+PlatinumSmall in perf_ctdev.yaml: speed-up 0.934 (6.6% slowdown) only at threshold 1e-10, its best of 19 variants; at threshold 0 the speed-up is 0.144 (6.95x slower), which content.tex:628 itself reports as 'nearly 7 times slower'. Line 630 states the best threshold cannot be identified in advance. Abstract line 141 partially discloses ('is the difference between a slowdown and near-parity for the smallest') but line 139 presents 7% unconditionally.
- **Recommendation:** Make line 139 carry its condition, e.g. 'the smallest model tested is slowed - by 7% at its best sparsification threshold, and sevenfold without one', or swap the order so the thresholding sentence precedes the 7% figure.

### Gas-phase approximations, sec:ra (approx_ctdev)

**RA-4** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:443`

- **Claim:** 'C1 is the most ill-conditioned by more than three orders of magnitude' overstates the margin: it holds only against the best-conditioned model (C5) and only in three of the four cases; against the runner-up A3 the margin is 1-2 orders, shrinking to a factor of 1.85 for the fully exact preconditioner.
- **Evidence:** approx_ctdev.yaml WSR condition numbers - C1: {base 1.0233e23, efo 1.0233e23, etb 3.6973e22, etb-efo 6.2131e21}; A3: {3.1096e21, 3.1096e21, 4.3053e20, 3.3562e21}; A2: {7.2552e19, 7.1931e19(etb), 6.7620e19(etb-efo)}; C5: {1.0708e19, 1.0708e19, 1.4851e19, 1.3252e19}. C1/A3 per case: 32.9x, 32.9x, 85.9x, 1.85x (log-mean gap 1.3 decades). C1/C5 per case: 9556x (3.98 dec), 9556x, 2490x (3.40 dec), 468.8x (2.67 dec). So '>3 orders' fails vs A3 in every case and fails vs C5 in the etb-efo case. The ordering claim itself (C1 worst, C5 best, A2/A3 between, for both condition and speed-up) IS confirmed in all four cases. PAPER_STATUS.md line 101 carries the same '>3 orders of magnitude' phrasing.
- **Recommendation:** Soften to what the data support, e.g. 'C1 is the most ill-conditioned in every case, sitting two to four orders of magnitude above the best-conditioned model', or drop the numeric margin and keep the (verified) ordering claim.

### Reactor network / biodiesel EGR (biodiesel_egr_data)

**EGR-1** [CONFIRMED] — `content.tex:291`

- **Claim:** "each individual case was run as an isolated process on a single machine, and every reported clocktime is the mean of five repeats" — false for every network clocktime, on both counts.
- **Evidence:** Repeats: biodiesel_egr_data/sweep_results.json holds exactly one wall value per (config,N) cell and biodiesel_egr.py sweep()/sweep_one() has no repeat loop; N10_egr20_full_final.json (73-min precon light-off) and N10_egr20_mass.log (dense run) are each a single run. Isolation: file birth/mtimes show the two precon N=10 runs (EGR on/off) both started Aug 7 12:33:38 and ran concurrently until 13:46:10/14:12:54, and the dense N=10 run started 13:28:23 — overlapping both precon runs for ~45 min — then overlapped the connector.py campaign (connector_run.log Aug 8 08:48–11:24) and approx_ctdev (12:25–12:28), so the 73-min and 22.6-h wall times were measured under core contention.
- **Recommendation:** Restrict the sentence to the WSR campaigns (perf_ctdev nruns=5) and state explicitly that the network sweep cells and both N=10 light-off runs are single measurements, with the N=10 runs partially contended.

**EGR-2** [ADJUSTED] — `content.tex:288`

- **Claim:** Blanket claim that "The problems were set up ... an ignition event around 4e-4 s with steady state occurring around 1e-3 s" does not describe the network problem as the paper defines and depicts it.
- **Evidence:** The network light-off scenario (defined at content.tex:297 and shown in fig:egr-lightoff) has stage-1 ignition at 0.17 ms and a front reaching stage 10 at 109.3 ms, simulation ending at 112.6 ms with no steady state near 1e-3 s (N10_egr20_full_final.json: hop times 0.17, 6.07, 18.09, 30.36, 42.98, 56.24, 69.35, 82.86, 95.64, 109.33 ms; final_time_s=0.11264). The paper itself quotes 112.6 ms at line 536 — five orders beyond 1e-3 s.
- **Recommendation:** Scope the 4e-4 s / 1e-3 s sentence to the well-stirred reactor cases and give the network light-off its own timescale statement (front spanning ~0.2–109 ms).
- **Verifier adjustment:** Defect real, one arithmetic slip in the note. Recomputed hop times from N10_egr20_full_final.json records (first sample with T[i]>=1500 K): 0.17, 6.07, 18.09, 30.36, 42.98, 56.24, 69.35, 82.86, 95.63, 109.33 ms; final_time_s=0.112645, last_stage_ignite_time_s=0.109325 — matches finder (95.63 vs their 95.64 is sampling rounding). The network light-off as described at content.tex:297 and plotted in fig:egr-lightoff has no ignition at 4e-4 s network-wide and no steady state near 1e-3 s (at t=1e-3 s only stage 1 has ignited), so line 288's blanket claim mis-describes it. CORRECT the note: 112.6 ms is ~2 orders of magnitude beyond 1e-3 s (factor ~113), not 'five orders'. Severity major stands.

**EGR-3** [CONFIRMED] — `content.tex:297 and content.tex:521`

- **Claim:** The network configuration described in Test Problems (only reactor 1 initialized with reactants, rest air) is not the configuration the fixed-step probe behind fig:egr-scaling actually used, and the wall-heat-loss difference between the two network configurations is disclosed nowhere.
- **Evidence:** biodiesel_egr.py sweep_one() calls egr_catalytic_chain without cold_downstream (default False per model_base.py:1606), so every stage is initialized with the fresh 1350 K fuel/air charge, and passes wall_u=30.0, wall_a=1.0 (U*A=30 W/K per stage, model_base.py:1646-1650 builds 10 ct.Walls). The light-off runs behind fig:egr-lightoff and the 73-min/22.6-h comparison instead use trajectory_autostop.py with cold_downstream=True and wall_u=0.0 (adiabatic; JSON top-level wall_u=0.0). The paper describes only the cold-downstream setup (line 297), never mentions walls, and line 519 says the probe uses "the ... network described in Section [test-probs]".
- **Recommendation:** Add one sentence in sec:perf stating the probe's actual configuration (all stages initialized hot, wall cooling U*A=30 W/K/stage) and that the light-off runs are adiabatic with only stage 1 hot; or re-run the probe under the light-off configuration.

**EGR-4** [CONFIRMED] — `content.tex:535-536`

- **Claim:** The direct-solver run did not stop at the quoted 22.6 h / 4002 steps / 0.84 ms — the run log continues to 33.0 h / 5802 steps / 5.78 ms, so the 0.84-vs-112.6 ms contrast (134x) overstates the simulated-time gap at the run's actual end (19.5x).
- **Evidence:** N10_egr20_mass_partial.json's last record (loop step 4000: wall 81504.62 s = 22.640 h, steps 4002, t=8.4336e-4 s) is merely the last periodic JSON dump (written every 2000 steps). N10_egr20_mass.log continues monotonically in one run to loop step 5800: steps=5802, t=5.776236e-3 s, wall=118663.59 s = 32.96 h (mtime Aug 8 22:29). At the log's end: 27.3x precon's 4347.5 s runtime, and 112.64/5.776 = 19.5x less simulated time; stage 2 was still igniting (T1=1483 K) and stages 3-10 cold, so "did not finish" remains true (extrapolating the improved post-ignition pace of ~0.13 ms per 1000 s, completing 112.6 ms needs roughly 9+ more days).
- **Recommendation:** Either update the numbers to the end-of-log state (33.0 h, 5802 steps, 5.78 ms) or state explicitly that 22.6 h / 4002 steps / 0.84 ms is a checkpoint of a longer unfinished run; "limit of our patience" currently implies the run ended there.

### Cross-reactor Jacobian terms, sec:connector (connector / connector_egr)

**CONN-1** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:552 (also 556, and the fig:connector-full curves)`

- **Claim:** The fourth ablation level ('additionally including pressure dependence') adds zero Jacobian entries on every network in the paper, so presenting it as a distinct tested coupling term ('each including one additional coupling term over the last') is misleading; its curve is a run-to-run-noise replicate of the species level.
- **Evidence:** Code path: the epd flag acts only through includePressureSpecies -> FlowDevice::addMassFlowRateJacobian -> ReactorBase::addPressureJacobian (cantera/src/zeroD/FlowDevice.cpp:76-107), which is an empty default ({} at cantera/include/cantera/zeroD/ReactorBase.h:425-426) for the IdealGasConstPressureMoleReactor used by both n_reactors (model_base.py:2043) and egr_catalytic_chain (model_base.py:1543ff); only IdealGasMoleReactor overrides it, and walls are skipped in all scenarios. Data: in all 36 (model,N) cells of connector.yaml, flow-comp vs flow-comp-pcomp have IDENTICAL nonzero_elements and IDENTICAL step counts (0/36 differ); steps are likewise identical between the two levels in every connector_egr_data, connector_egr_butane_data, and connector_egr_isooctane_data cell. Any clocktime difference between the two curves (e.g. IsoOctane N=6: 110.73 s vs 107.47 s) is noise.
- **Recommendation:** Add one sentence stating that for the constant-pressure reactors used here the pressure(-composition) term contributes no entries (dP/dstate = 0), so the fourth level is expected to coincide with the third — which the data confirms; or collapse the presentation to three effective levels.

### Figures: provenance, captions, generators

**FIG-03-wsr-trajectory-wrong-problem** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:296,302-303 (fig:wsr); also sec:ra figures at 390-421 vs sec:perf/sec:ta figures`

- **Claim:** The fig:wsr trajectory (Hydrogen_PlatinumSmall_0ep00_well_stirred_reactor.pdf) was generated from the harness problem `well_stirred_reactor` — a closed constant-volume IdealGasMoleReactor with no inlets or outlets — while the text at line 296 says "This system has a constant flow of reactants in and flow of products out", and every performance/thresholding number labeled "well-stirred reactor" comes from the different harness problem `plug_flow_reactor` (flow-through IdealGasConstPressureMoleReactor with MassFlowController + PressureController).
- **Evidence:** Filename suffix is the problem method name (model_base.py:614 builds curr_name from classifiers + func.__name__); well_stirred_reactor at model_base.py:1025-1055 creates a closed IdealGasMoleReactor (no reservoirs/flow devices), plug_flow_reactor at model_base.py:872-903 creates the flow-through reactor. perf_ctdev.yaml and perf_ctdev_nosurf.yaml contain NO well_stirred_reactor entries (problems: plug_flow_reactor 300 cells each); approx_ctdev.yaml contains both, and approx_figures.py:34 selects PROBLEM="well_stirred_reactor" for the sec:ra figures. So "the well-stirred reactor" denotes two different physical configurations: sec:ra uses the closed const-V reactor, sec:perf/sec:ta use the flow-through const-P reactor, and the demo trajectory shows the closed one while the accompanying sentence describes the flow-through one. The rendered figure shows constant residual H2 of ~4.7e-4 kmol (~13% of initial 3.65e-3), which for a closed reactor is equilibrium residual, not the flow-sustained level the text implies.
- **Recommendation:** Either regenerate fig:wsr from a plug_flow_reactor plot run (matching the performance campaign) and keep the flow sentence, or fix line 296 to describe the closed reactor; and state explicitly which configuration each section's data uses (or re-run sec:ra figures from approx_ctdev.yaml's plug_flow_reactor entries, which exist and give qualitatively identical values).

**FIG-04-steps-ratio-caption-inverted** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:398 (fig:ra-steps-ratio caption); same inversion in body text at content.tex:380`

- **Claim:** The caption "Ratio of preconditioned solver to direct solver steps" states the inverse of the plotted quantity, which is direct(mass) steps divided by preconditioned steps.
- **Evidence:** approx_figures.py:52 computes steps_ratio = int(mass["numerical"]["steps"]) / int(n["steps"]) where n is the preconditioned entry. Recomputed from approx_ctdev.yaml (well_stirred_reactor): A2 2.168-2.177, A3 2.171-2.235, C1 1.909-1.960, C5 2.288-2.291 — all >1, and the rendered figure shows bars at ~1.9-2.3. Under the caption's reading the values would be ~0.35-0.52.
- **Recommendation:** Change caption and line 380 to "ratio of direct (mass-fraction) solver steps to preconditioned solver steps" (or invert the computed ratio).

**FIG-05-best-threshold-selection-undisclosed** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:474 (fig:clocktime), 499-507 (fig:wsr_noplat, fig:wsr_plat_so), and dependent text at 479-481, 490`

- **Claim:** Every preconditioned point in the clocktime and speed-up figures is the per-model minimum runtime over all 19 threshold variants (0 and 1e-1..1e-18), but neither captions nor text disclose this selection; a reader would assume one fixed configuration.
- **Evidence:** wsr_figures.py:_load (lines 71-97) and _load_nosurf (27-52) take best = min runtime over THRESH_TOKENS including 0ep00. The choice is material: Hydrogen+PlatinumSmall unthresholded speedup is 0.144 (7x slower) but the figure plots its best-threshold 0.934; the headline "ranging from 0.93 to 52" (line 479) and the 15-to-64-species break-even bracket (line 490) both rest on best-threshold values. The sec:ta text (line 628) separately confirms 0.93 is H2's best-threshold value.
- **Recommendation:** Add to the captions/text: "each preconditioned point uses the model's best-performing threshold from the 19-value sweep of Section sec:ta" — this also strengthens rather than weakens the narrative, since sec:ta then quantifies the sensitivity.

**FIG-06-forkera-butane-contours** [CONFIRMED] — **known-open** (already tracked in PAPER_STATUS §7) — `walker-thesis/surf-chem-paper/content.tex:642,649 (fig:param_phi, fig:param_T)`

- **Claim:** Phicontour_0.9_Butane.jpg and Tcontour_1350_Butane.jpg are still referenced and are the only remaining fork-era data in the paper: despite Aug 4 2026 mtimes they are re-plots of Feb-2025 ext_prec-fork sweep data, not ct-dev results.
- **Evidence:** Both files present in figures/ (mtime Aug 4 22:58), referenced at lines 642 and 649; no ct-dev Butane parametric sweep exists in scripts/surf-journal (no generator or data for them among the ct-dev campaigns). PAPER_STATUS.md:515 ("Still fork-era. The Butane parametric contours ... need a fresh sweep; not started").
- **Recommendation:** Re-run the Butane phi/T threshold sweep on ct-dev and regenerate, or cut the two contours and the paragraph at 656-659; tracked in PAPER_STATUS sec 7.

### Mathematics, internal consistency, editorial

**MATH-THRESH-ABS** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:276`

- **Claim:** The thresholding definition lacks an absolute value: as printed, every negative off-diagonal entry is pruned regardless of magnitude, which is not what the implementation does.
- **Evidence:** Case 1 reads '0 if P[i,j] < xi and i != j'. Any negative entry (e.g., -5 with xi = 1e-10) satisfies P < xi and is zeroed. The shipped implementation prunes on magnitude, off-diagonal only: cantera/src/numerics/AdaptivePreconditioner.cpp:61 'if (std::abs(it.value()) < m_threshold && it.row() != it.col())'. With |.| inserted, the two printed cases are exact logical complements (case 2 'i=j or |P|>=xi' is the negation of case 1), so the case structure itself is exhaustive and consistent - only the absolute value is missing.
- **Recommendation:** Write both comparisons on |P[i,j]|: '0 if |P[i,j]| < xi and i != j; P[i,j] if i = j or |P[i,j]| >= xi.'

**MATH-THRESH-MECH** [CONFIRMED] — **known-open** (already tracked in PAPER_STATUS §7) — `walker-thesis/surf-chem-paper/content.tex:605-606 (also 272, and surf-chem-paper.tex:141)`

- **Claim:** Sec:ta's causal story ('impacts performance by improving sparsity', 'a more-sparse preconditioner can improve performance') and the abstract's 'Magnitude-based removal of off-diagonal elements to improve sparsity' misstate what thresholding can do on the shipped ct-dev implementation: pruning zeroes values in place and cannot change the stored sparsity structure or the ILUT factorization cost.
- **Evidence:** Verified in the checkout at commit 9fade70c7: (1) AdaptivePreconditioner::prunePreconditioner (AdaptivePreconditioner.cpp:56-66) iterates existing stored nonzeros and sets it.valueRef() = 0 - entries are never removed from the structure; factorize() calls makeCompressed() (line 46), which retains explicit zeros (Eigen's prune() is never called). (2) Eigen sizes the ILUT fill budget from stored entries: IncompleteLUT.h:270 'Index fill_in = (amat.nonZeros()*m_fillfactor)/n + 1', so the budget is identical at every threshold. (3) The initialize() guard bug (AdaptivePreconditioner.cpp:30-35: both branches test m_drop_tol == 0) means setIlutFillFactor never runs and the solver keeps Eigen's constructor default fillfactor 10 (IncompleteLUT.h:120). Hence the measured 13.8% median variation (content.tex:622) can only be value-mediated (zeroed values changing the ILUT factors and GMRES convergence), not structure/sparsity-based. PAPER_STATUS.md sec 7 threshold_probe corroborates: numeric nonzeros fall 14,345,024 -> 20,213 (710x) while wall time stays flat (214-298 s) and steps 266-274.
- **Recommendation:** Reword content.tex:272 ('zeroing' not 'removing'), content.tex:605-606, and abstract line 141: thresholding zeroes small off-diagonal values of the preconditioner before factorization; on the current implementation it does not alter the stored sparsity pattern or the ILUT fill budget, so its effect operates through the numerical content of the incomplete factors rather than through structural sparsity. PAPER_STATUS sec 7 already tracks this as awaiting an author decision.

**CONS-ABS-RHO** [CONFIRMED] — `walker-thesis/surf-chem-paper/surf-chem-paper.tex:142 vs content.tex:516`

- **Claim:** Abstract claims 'factor of speed-up depends more on the system and physical process than model size', but the body reports the number of species as the strongest correlate of speed-up (Spearman rho = 0.94).
- **Evidence:** content.tex:516: 'the condition number ... correlates with speed-up across these models (Spearman rho = 0.83) ... and the number of species is the stronger correlate of the two (rho = 0.94)'. rho = 0.94 is the strongest correlation reported anywhere in the paper, so 'depends more on the system ... than model size' contradicts the body. The defensible body claim (content.tex:540) is that there is substantial dependence beyond size, not dominance over size.
- **Recommendation:** Soften the abstract to match: e.g., 'but the factor of speed-up depends on the system and physical process as well as model size' or '...is not determined by model size alone'.

**CONS-ABS-7PCT** [CONFIRMED] — `walker-thesis/surf-chem-paper/surf-chem-paper.tex:139 vs content.tex:628-629`

- **Claim:** Abstract states 'the smallest model tested is slowed by 7%' without qualification, but 0.93 speed-up is achieved only at hydrogen's best threshold (1e-10); the default unthresholded configuration is nearly 7x slower.
- **Evidence:** content.tex:628-629: 'unthresholded, preconditioning makes it nearly 7 times slower than the direct solver, while its best threshold recovers it to 0.93, or near-parity'; content.tex:630: the best threshold 'is not the best for any other model, and no rule from the model itself identifies it in advance'. The abstract's later sentence (line 141, 'the difference between a slowdown and near-parity') only partially discloses this; 'a slowdown' understates 'sevenfold'. Related: conclusion content.tex:671 says the preconditioning overhead is 'comparable to the cost of the simulation itself', which also understates a ~7x slowdown (overhead ~6x the simulation cost).
- **Recommendation:** Qualify in the abstract: 'the smallest model tested is slowed by 7% at its best threshold (and sevenfold without thresholding)', and align content.tex:671 ('several times the cost of the simulation itself').

---

## Minor findings

### WSR performance & thresholding (perf_ctdev / perf_ctdev_nosurf)

**WSR-09** [ADJUSTED] — `walker-thesis/surf-chem-paper/content.tex:622`

- **Claim:** "the median model varies by 13.8% about its unthresholded value": the statistic is undefined, does not exactly reproduce on the committed data (closest reproductions 13.3-13.5%), and understates the full threshold spread (median 40%).
- **Evidence:** From perf_ctdev.yaml (14 models excluding H2): median over models of |median-across-thresholds - unthresholded|/unthresholded = 13.33%; median of median|su_th - su_0|/su_0 = 13.50%; but median of (max-min)/su_0 = 40.1% and median of max|su_th - su_0|/su_0 = 34.8%. perf_ctdev.yaml was re-combined 2026-08-10 13:33, after the text was drafted, which may explain 13.8 vs 13.3-13.5. PAPER_STATUS.md line 111 records 13.8% as the ct-dev recomputation of a fork-era 2.7% figure.
- **Recommendation:** Define the statistic in the sentence (median-over-models of the median deviation from unthresholded) and recompute from the current committed YAML after fixing the box-merge bug (WSR-04); consider also quoting the full-spread figure (~40%) so 'small compared to the speed-up itself' is honest.
- **Verifier adjustment:** Core confirmed: statistic at content.tex:622 is undefined and definition-sensitive (plausible definitions span 8.58%-15.12%), and the full spread is far larger (median (max-min)/su0 = 40.1%, median max|dev|/su0 = 34.8%). Adjust the detail: closest reproductions are 13.50% (excl-H2, median-over-models of median |su_th-su0|/su0 over the 18 nonzero thresholds) and 13.77% (same but mean-deviation over ALL 15 models incl H2, matching 13.8% to rounding yet contradicting the sentence's own 'every model larger than H2' scoping) - not 13.3-13.5%. perf_ctdev.yaml mtime 2026-08-10 13:33 confirmed; PAPER_STATUS.md ~line 111 records 2.7%->13.8%.

**WSR-10** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:482`

- **Claim:** "The surface contributes only 11 species and 24 reactions" is not true of the smallest configuration: for Hydrogen the attached surface has 5 species and 14 reactions.
- **Evidence:** perf_ctdev.yaml thermo blocks: Hydrogen-PlatinumSmall surface_species=5, surface_reactions=14 (carbon-free subset); all other 14 models 11/24. The 15-species crossover figure at line 491 (10+5) depends on this.
- **Recommendation:** Say 'at most 11 species and 24 reactions (5 and 14 for the carbon-free hydrogen pairing)'.

**WSR-11** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:490`

- **Claim:** "the largest eigenvalue of the preconditioner is essentially unchanged when the surface is attached (a median factor of 0.98)" — the median reproduces but per-model factors span 0.22 to ~4700, so 'essentially unchanged' misdescribes the distribution.
- **Evidence:** max_eigenvalue(surf)/max_eigenvalue(nosurf) at best thresholds from the two YAMLs: median 0.980 (matches 0.98), but Hydrogen 3864x, GRI 4690x, TwoMethylnonadecanePt 0.22x, NHexadecanePt 0.60x. At threshold 0: median 1.02, Hydrogen 3705x, GRI 3647x. The two smallest models' eigenvalues rise by 3+ orders of magnitude, which if anything supports the fast-timescale hypothesis the sentence declines to endorse.
- **Recommendation:** Report the median with its spread ('median factor 0.98, but 3-4 orders of magnitude larger for the two smallest models') — the existing hedge about it being an end-of-integration snapshot can stay. PAPER_STATUS section 7 tracks the underlying explanation as open, but not this distributional misstatement.

**WSR-12** [CONFIRMED] — `walker-thesis/surf-chem-paper/surf-chem-paper.tex:142`

- **Claim:** Abstract: "factor of speed-up depends more on the system and physical process than model size" conflicts with the paper's own strongest correlation, Spearman rho(speed-up, size) = 0.94 at content.tex:516.
- **Evidence:** Recomputed Spearman speed-up vs total species = 0.936 from perf_ctdev.yaml — species count is reported in sec:perf as 'the stronger correlate of the two'. The abstract sentence, as written, says the opposite; what sec:perf actually shows is large spread among models of similar size, on top of a strong size trend.
- **Recommendation:** Reword to 'speed-up grows with model size but varies severalfold among models of similar size depending on the system and physical process'.

**WSR-13** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:609-611`

- **Claim:** sec:ta announces a dedicated threshold study of 'models A2, A3, C1, and C5 ... with no gas-phase preconditioner approximations applied' whose results never appear anywhere in the section.
- **Evidence:** The section's only exhibits are fig:total_bw (all 15 models with surface, from perf_ctdev.yaml) and the two butane contours. No A2/A3/C1/C5-specific threshold figure or number follows; approx_ctdev.yaml covers approximation cases, not a threshold sweep, and no ct-dev campaign matches the described setup. Appears to be a leftover from the fork-era paper structure (jth.db-based).
- **Recommendation:** Delete the two sentences or replace them with the study they actually ran; if kept, the A3/C1 threshold sweep would need to be run on ct-dev.

### Gas-phase approximations, sec:ra (approx_ctdev)

**RA-5** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:448`

- **Claim:** 'including fall-off reactions changes it [sparsity] not at all' and line 449's 'for every model tested, enabling fall-off reactions leaves the nonzero structure ... and the condition number essentially unchanged' are exactly true only for the base->include-fall-off comparison; enabling fall-off ON TOP OF third-body changes sparsity by 2-7 points and the condition number by factors of 6-8.
- **Evidence:** approx_ctdev.yaml WSR: base vs efo are bit-identical in sparsity, lin/nonlin iterations, and condition for all four models (e.g. A2 80.92%/2936/1584/7.2552e19 in both). But etb vs etb-efo: sparsity A2 43.92->46.04, A3 45.25->42.03, C1 53.69->46.91, C5 49.60->46.56 (%); condition C1 3.6973e22->6.2131e21 (6.0x down), A3 4.3053e20->3.3562e21 (7.8x up). C5's speed-up also jumps 1.2898->2.0909 on this same toggle (the paper does treat C5 as the exception at line 452, but the blanket 'for every model tested ... unchanged' at 449 is contradicted by these etb->etb-efo deltas).
- **Recommendation:** Qualify both sentences to the fall-off-alone comparison, e.g. 'enabling fall-off reactions alone leaves ... unchanged relative to the fully approximate case'; the headline conclusion (third-body terms carry the structural cost, base 81% -> 42-54%) survives intact.

**RA-6** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:452`

- **Claim:** C5's most-approximate-case speed-up is stated as 1.43 but the data give 1.42.
- **Evidence:** approx_ctdev.yaml: C5-mass WSR runtime 0.684099 s / C5-0ep00 runtime 0.480146 s = 1.4248, which rounds to 1.42, not 1.43. The paired 2.09 (C5-0ep00-etb-efo: 0.684099/0.327174 = 2.0909) is correct.
- **Recommendation:** Change 1.43 to 1.42 (or 1.42x) so the pair matches the figure data.

**RA-7** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:380`

- **Claim:** The steps ratio is described backwards: line 380 ('ratio of preconditioned solver time steps to direct solver time steps') and the fig. caption at line 398 ('Ratio of preconditioned solver to direct solver steps') define precon/direct, but the plotted quantity is direct/precon.
- **Evidence:** approx_figures.py:52 computes steps_ratio = mass steps / preconditioned steps, giving values 1.91-2.29 (>1), which is what fig:ra-steps-ratio shows; the paper's own later usage ('2.5-3.0 times fewer steps', line 673) also reads the ratio as direct/precon. The commented-out equation at content.tex:381-383 has the same inversion.
- **Recommendation:** Flip the wording in line 380 and the caption at 398 to 'ratio of direct-solver steps to preconditioned-solver steps' (and fix the commented equation if it is ever restored).

**RA-8** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:673`

- **Claim:** 'The preconditioned solver consistently required about 2.5-3.0 times fewer steps than the direct solver regardless of model' is contradicted by the sec:ra campaign, where the ratio is 1.91-2.29 for all four models.
- **Evidence:** approx_ctdev.yaml WSR direct/precon step ratios: A2 2.168-2.177, A3 2.171-2.235, C1 1.909-1.960, C5 2.288-2.291 - all below the quoted 2.5 floor. The 2.5-3.0 range presumably comes from the perf_ctdev campaign (different end-time methodology: fixed endtime vs sec:ra's steady-state lookup - see approx_ctdev.py docstring lines 9-15), so 'regardless of model' overgeneralizes across campaigns. Note the between-model ratio spread within sec:ra (1.91 vs 2.29, ~20%) also slightly weakens 'explains none of the variation', though within-model invariance across approximation cases (<=3%) is solidly confirmed. Primary grounding of the 2.5-3.0 range is the perf auditor's domain - flagged here because sec:ra's data sit outside it.
- **Recommendation:** Either widen the range to cover both campaigns (roughly 1.9-3.0) or scope the sentence to the WSR performance sweep and note the approximation-study ratios separately.

### Reactor network / biodiesel EGR (biodiesel_egr_data)

**EGR-5** [CONFIRMED] — `content.tex:521-524`

- **Claim:** "each solver takes a fixed number of steps" lets the reader assume equal step counts, but the budgets differ 5x (500 precon vs 100 mass), and the line-524 time contrast inherits that factor.
- **Evidence:** biodiesel_egr.py:85-86: SWEEP_PRECON_RUNSTEPS=500, SWEEP_MASS_RUNSTEPS=100. Per-step normalization is genuinely cost/steps (paper_figures(): 1000*wall/steps, steps==runsteps in sweep_results.json), so the 491.8 ratio is unaffected; but the "3.5e-5 s vs 3.3e-9 s, roughly four orders" time comparison decomposes as mean-step-size ratio 2139.8x times the 5.0x budget ratio = 1.070e4 — the per-step-size gap is ~3.3 orders, not 4. Measured walls also include network-construction time (t0 set before egr_catalytic_chain in sweep_one).
- **Recommendation:** State both step budgets (500 and 355... i.e., 500 vs 100) explicitly, and either quote the mean step-size ratio (~2100x) or note the time contrast includes the 5x budget difference.

**EGR-7** [CONFIRMED] — `content.tex:298`

- **Claim:** "each reactor ignites in sequence, at a nearly constant time interval" — holds only downstream of stage 2; the first interval is half the others.
- **Evidence:** N10_egr20_full_final.json (EGR on, the plotted solid curves): hop intervals 5.90, 12.02, 12.27, 12.61, 13.27, 13.11, 13.51, 12.77, 13.69 ms — intervals 2-9 cluster at 12.0-13.7 ms (mean 12.9, +/-7%), but stage1->2 is 5.90 ms because stage 1 self-ignites at 0.17 ms rather than waiting for flow arrival. EGR off shows the same pattern (6.87 then 12.8-16.3 ms).
- **Recommendation:** Qualify as "after the first stage-to-stage hop, at a nearly constant interval of ~13 ms" (or similar).

**EGR-8** [CONFIRMED] — `content.tex:536`

- **Claim:** "its first step alone required 143 s simply to allocate and assemble the dense Jacobian" — the 143 s is real but it is the first *measured* step (CVODES counter already at 2 after an untimed setup step), and the cost includes the dense LU factorization, not just allocation/assembly.
- **Evidence:** N10_egr20_mass_partial.json records[0]: wall_s=143.35 at solver steps=2 (trajectory_autostop.py runs one step inside egr_catalytic_chain via runsteps=1 before t0 is set, so the timed loop's first net.step() is CVODES step 2). Cumulative counters at that record: jac_evals=1, lin_solve_setups=2, lin_rhs_evals=38000 (= n_vars, i.e. exactly one finite-difference dense Jacobian), so the step also performed a 38000x38000 dense LU (setup) — factorization plausibly dominates. By contrast the precon run's first measured step took 0.19 s (N10_egr0_full.log line 3).
- **Recommendation:** Reword to e.g. "a single early step required 143 s, dominated by assembling and factorizing the dense Jacobian".

**EGR-9** [CONFIRMED] — `content.tex:330 (vs content.tex:321)`

- **Claim:** Table 1's Hydrogen row lists 29 reactions, but the mechanism has 28; line 321's "42 reactions" total is the internally consistent number (28 gas + 14 surface subset), so the table row is the outlier.
- **Evidence:** cantera_adaptive_testing/models/hydrogen-10-28.yaml: gas phase 10 species, top-level reactions list length 28 (parsed with PyYAML). 28+14=42 matches line 321's smallest configuration (10+5=15 species also checks); 29+14=43 would contradict it. (Table 1 itself may be another auditor's dimension — flagged here because line 321's arithmetic depends on it.)
- **Recommendation:** Change the Hydrogen row's reaction count to 28.

### Cross-reactor Jacobian terms, sec:connector (connector / connector_egr)

**CONN-2** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:549`

- **Claim:** The description of Cantera's flags ('a flow-device coupling term dependent on temperature alone, and two extensions ... species mass-fraction and pressure dependence') mislabels the API semantics on both ends.
- **Evidence:** Per cantera (9fade70c7) include/cantera/zeroD/Reactor.h:135-143: skip-flow-devices omits ALL flow-device coupling terms — in general this includes pressure-difference derivatives w.r.t. T and V for pressure-driven devices (retained by default), not temperature alone; skip-connector-pressure-composition-dependence omits only 'the species-mole part of pressure derivatives' (pressure-COMPOSITION dependence), not pressure dependence generally. 'Temperature alone' happens to be exact here only because all reactors are constant-pressure types whose addPressureJacobian is a no-op — and note the inter-reactor couplers in n_reactors are actually ct.PressureController(K=1e-5) devices primaried on one MassFlowController (model_base.py:2051-2057), with flow constant only because constant-pressure reactors pin delta-P; the flow level's extra entries in the data are exactly the cross-reactor temperature columns (e.g. Hydrogen N=10 nnz 815 vs exclude 807).
- **Recommendation:** Reword to: the base term carries the flow-connected upstream state's temperature dependence (for the constant-pressure, constant-flow networks used here), the first extension adds flow-carried species mass-fraction dependence, and the second adds the species part of pressure derivatives (which vanishes for constant-pressure reactors — see CONN-1).

**CONN-3** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:590`

- **Claim:** '...a sharp reversal of the same mechanism's behaviour in Section sec:perf, where the identical preconditioner instead solves the network's light-off scenario in a small fraction of the direct solver's time' — 'the identical preconditioner' is wrong on its face: sec:perf uses the exclude-level (default skip-all) preconditioner, while the sentence's subject is the species-enabled configuration.
- **Evidence:** The sentence's grammatical referent is the species-mass-fraction-enabled preconditioner just measured at 6.9-12.0x slower; sec:perf's results are produced with the connector terms neglected (biodiesel_egr.py uses ModelBase defaults, all skip flags true). In this very study the exclude-level preconditioner remains 16.9-58.9x FASTER than the direct solver (connector_egr_data: mass/exclude runtime = 29.84/1.77, 155.36/2.75, 37.81/1.85, 161.96/2.75), so the reversal is caused solely by the added terms, not shared by 'the identical preconditioner'.
- **Recommendation:** Replace 'the identical preconditioner' with 'the same preconditioned solver in its default configuration (connector terms neglected)' or similar.

**CONN-6** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/surf-chem-paper.tex:164`

- **Claim:** The Supplementary Material note says the companion document gives 'the full derivation of the coupled-reactor Jacobian summarized in Section~\ref{sec:connector}', but the derivation (Eq. eq:netjac) is summarized in the Methods subsection 'Coupled Systems of Reactors', not in sec:connector, which reports the ablation study.
- **Evidence:** Eq. eq:netjac and the block-Jacobian summary are at content.tex:229-257; sec:connector (content.tex:545) only references Eq. eq:netjac and presents the term studies.
- **Recommendation:** Point the reference at the Methods subsection (give it a label) or reword to 'the cross-reactor terms studied in Section sec:connector'.

### Figures: provenance, captions, generators

**FIG-07-wsr-caption-omits-pts** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:303`

- **Claim:** fig:wsr caption says "Moles of diatomic hydrogen and water" but the figure has three traces: H2, H2O, and PT(S) (surface open-site coverage, flat at ~0).
- **Evidence:** pdftotext and rendered PNG of Hydrogen_PlatinumSmall_0ep00_well_stirred_reactor.pdf show legend entries H2, H2O, PT(S); the runtype='plot' branch (model_base.py well_stirred_reactor) plots fuels + products + surface species.
- **Recommendation:** Add PT(S) to the caption (e.g. "and platinum open-site coverage") or drop the PT(S) trace when regenerating.

**FIG-08-lightoff-caption-omits-egr-overlay** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:311`

- **Claim:** fig:egr-lightoff caption describes a single ten-reactor light-off trajectory but the figure overlays two complete runs — solid = EGR on (0.20), dashed = EGR off — 20 curves total, explained only inside the plot legend.
- **Evidence:** biodiesel_egr.py:physics_figures_n10 (lines ~710-737) plots T_on solid and T_off dashed for all 10 stages with legend entries "EGR on (0.20)" / "EGR off"; confirmed in rendered PNG.
- **Recommendation:** Extend the caption: "...showing a propagating light-off front; solid lines are the EGR-on (ratio 0.20) configuration, dashed the EGR-off configuration."

**FIG-09-connector-generalization-signposting** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:554 (citing fig:connector-steps at 567)`

- **Claim:** The text generalizes "for every model and network size tested" (four models) while the cited figure shows only Isooctane; the equivalent A2/GRI/Hydrogen panels exist in scripts/surf-journal/figures/ but are not in the paper, and only the subfigure captions signal the restriction.
- **Evidence:** connector-steps-ratio-{A2,GRI,Hydrogen}-n_reactors.pdf and connector-clocktime-* siblings exist (Aug 8 11:35) but are unreferenced. The generalization itself is data-true: max step deviation vs the exclude baseline over all N in connector.yaml is Hydrogen 0.90%, GRI 0.00%, A2 0.39%, IsoOctane 2.42% (text's 2.5% bound holds).
- **Recommendation:** Add a clause such as "(shown for Isooctane, the largest model; the other three behave identically, differing by at most 1%)" or cite the sibling figures as supplementary.

**FIG-10-condition-terminology** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:431 (vs caption at 414)`

- **Claim:** Body text calls the plotted quantity "the condition number of the semi-analytical Jacobian" but the logged statistic is the 2-norm condition number of the preconditioner matrix (I - gamma*J after thresholding); the fig:ra-mme caption ("of the preconditioner") is the correct one.
- **Evidence:** model_base.py:574: stats["condition"] = float(np.linalg.cond(prec_mat)); approx_figures.py:55 reads that key. cond(I-gamma*J) != cond(J) in general.
- **Recommendation:** Align line 431 (and the surrounding kappa(A) discussion) to say condition number of the preconditioner, matching the caption and the sec:perf wording.

**FIG-11-bw-caption-model-set** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:617`

- **Claim:** fig:total_bw caption says the variation is "over the models of Table 1", but only 15 of Table 1's 17 gas-phase models are plotted (A3 and C1 are absent from the perf campaign).
- **Evidence:** perf_ctdev.yaml contains exactly the 15 models listed in wsr_figures.py:MODELS, each with 19 preconditioned variants + mass (300 cells); A3 and C1 have no keys. The exclusion is stated at line 466 for sec:perf but not in this caption.
- **Recommendation:** Amend the caption to "over the 15 models of Table 1 used in Section 6 (excluding A3 and C1)".

### Table 1, mechanisms, bibliography

**T1-06** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:342`

- **Claim:** Toluene row cites mehl_chemical_2009 (2009 LLNL techreport), but the mechanism file's own header names a different publication.
- **Evidence:** gasoline-surrogate-1389.yaml description header: 'Gasoline Surrogate mechanism ver. 1.0 2012-03-30, M. Mehl, W. J. Pitz, C. K. Westbrook and H. J. Curran, "Kinetic Modeling of Gasoline Surrogate Components and Mixtures under Engine Conditions," Proc. Combust. Inst. 33 (1) (2011) 193-200. LLNL-MI-536371' — i.e. bib key mehl_kinetic_2011 (references.bib:258). The n-Heptane row (content.tex:340), whose file header names the same paper, already cites mehl_kinetic_2011, so the table is internally inconsistent.
- **Recommendation:** Cite mehl_kinetic_2011 for the Toluene (gasoline-surrogate) row, matching the mechanism's stated source and the n-Heptane row's practice.

**T1-07** [CONFIRMED] — `walker-thesis/surf-chem-paper/references.bib:604 and references.bib:2272`

- **Claim:** The same Herbinet/Pitz/Westbrook paper appears twice in the compiled reference list under two keys.
- **Evidence:** herbinet_detailed_2010 (references.bib:604) and herbinet2010detailed (references.bib:2272) are both 'Detailed chemical kinetic mechanism for the oxidation of biodiesel fuels blend surrogate', Combust. Flame 157(5):893-908, 2010. Both are cited (herbinet2010detailed at content.tex:7,11; herbinet_detailed_2010 in Table 1 rows content.tex:344-345), so both land in the compiled bibliography: surf-chem-paper.bbl \bibitem entries at lines 23 and 276 (54 bibitems total).
- **Recommendation:** Collapse to one key (e.g. keep herbinet_detailed_2010 and replace the two intro citations, or vice versa) so the paper's reference list does not contain the same paper twice.

**T1-08** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:343`

- **Claim:** n-Hexadecane formula is typeset lowercase: '\textit{n-}\ce{c16h34}' renders 'n-c16h34'.
- **Evidence:** \ce{} does not case-correct, so the PDF shows lowercase 'c16h34'. Every other row uses uppercase element symbols, including the 2-Methyl-nonadecane row (content.tex:346), which is typeset '\ce{C20H42}-2' even though that mechanism's species name is lowercase 'c20h42-2' (models.py:386) — so mirroring the mechanism's lowercase species naming ('nc16h34', models.py:269) is not the table's convention.
- **Recommendation:** Change to \textit{n-}\ce{C16H34}.

**T1-09** [CONFIRMED] — `walker-thesis/surf-chem-paper/references.bib:1495`

- **Claim:** deutschmann1996numerical bib entry has a misspelled author and a field conflict that BibTeX warns about.
- **Evidence:** Entry reads 'author={Deutschmann, Olaf and Schmidt, R and Behrendt, Frank and Warnat, J}' — the last author is Jürgen Warnatz ('Warnatz, J.'), not 'Warnat'. surf-chem-paper.blg line 8: "Warning--can't use both volume and number fields in deutschmann1996numerical" (elsarticle-num style). These are the only .blg warnings touching the audited span; there are no undefined-citation warnings in surf-chem-paper.log.
- **Recommendation:** Fix the author to 'Warnatz, J.' and drop either volume or number to silence the BibTeX warning.

### Mathematics, internal consistency, editorial

**CONS-CONCL-STEPS** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:673`

- **Claim:** 'required about 2.5 to 3.0 times fewer steps' uses the ambiguous 'N times fewer' construction; the direction is consistent but the phrasing should be recast as a ratio.
- **Evidence:** Per content.tex:380 the plotted quantity is the ratio of preconditioned to direct solver steps (fig:ra-steps-ratio); the intended meaning is that the direct solver takes 2.5-3.0x as many steps as the preconditioned solver (ratio ~0.33-0.4). '2.5 times fewer' literally parses as a negative count. Direction check passes; only the phrasing is defective. The numeric value itself is another agent's check.
- **Recommendation:** Reword to 'consistently required about one-third as many steps as the direct solver' or 'the direct solver required about 2.5-3.0 times as many steps'.

**CONS-13PCT** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:676 vs 622`

- **Claim:** Conclusion rounds the thresholding variation to 'approximately 13%' while the body states 13.8%, which rounds to 14%.
- **Evidence:** content.tex:622: 'the median model varies by 13.8% about its unthresholded value'; content.tex:676: 'approximately 13%'. PAPER_STATUS.md line 111-112 confirms the re-baselined value is 13.8% (fork-era was 2.7%). 13.8 rounds to 14, so 'approximately 13%' is a small understatement.
- **Recommendation:** Use '13.8%' or 'approximately 14%' in the conclusion.

**MATH-XI-COLLISION** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:272 vs 198-206`

- **Claim:** The threshold symbol xi collides with the cross-phase scaling variable xi_{m,j} defined 70 lines earlier in the same Methods section.
- **Evidence:** content.tex:198-206 defines the conditional variable xi_{m,j} (values A/V, V/A, 1) used in Eqs. surf_contrib/gas_contrib; content.tex:272 reuses xi as the scalar pruning threshold. Both appear in the same Preconditioner Formation narrative, inviting confusion between a Jacobian scaling factor and a tunable tolerance.
- **Recommendation:** Rename the threshold, e.g., epsilon_t, tau, or theta (delta, gamma, beta, nu, xi are already taken in the paper's notation).

**MATH-COND-PRECISION** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:432`

- **Claim:** 'log(kappa(A)) >~ precision(A)' is malformed: precision is a property of the working floating-point arithmetic, not a function of A, and the log base is unspecified.
- **Evidence:** The standard rule of thumb is that A is ill-conditioned relative to the working precision when kappa(A) approaches 1/eps_machine (~1e16 in IEEE double), i.e., when log10 kappa(A) approaches the number of significant decimal digits carried (~16); one loses about log10 kappa digits in the solution.
- **Recommendation:** Reword: 'ill-conditioned if log10 kappa(A) >~ p, where p is the number of significant decimal digits of the working precision (p ~ 16 for IEEE double precision)'.

**MATH-COND-DEPVARS** [ADJUSTED] — `walker-thesis/surf-chem-paper/content.tex:434`

- **Claim:** 'large changes in independent variables from small perturbations in the dependent variables' inverts (or at best obscures) the standard statement of ill-conditioning; in an ODE-integration paper 'independent variable' reads as time.
- **Evidence:** The conventional statement for solving Ax=b is that small relative perturbations in the data (A or the right-hand side b) can produce relative changes in the solution x amplified by up to kappa(A). The printed sentence is only defensible under a nonstandard reading where x in y=Ax is 'independent' and b 'dependent'; in the surrounding context (implicit ODE integration, where the independent variable is t and the dependent variables are the state) it is actively confusing.
- **Recommendation:** Reword: 'Ill-conditioned systems see large relative changes in the solution from small perturbations in the matrix or right-hand side, which creates convergence challenges for linear solvers.'
- **Verifier adjustment:** Not inverted: for b=Ax with x independent and b dependent, ill-conditioning means large changes in the solution x (independent) from small perturbations in b (dependent) — the printed sentence at content.tex:434 matches the standard bound ||dx||/||x|| <= kappa ||db||/||b|| under that reading. Defect is nonstandard/confusing terminology (in an ODE paper 'independent variable' reads as t), not an inversion. Keep severity minor; drop the 'inverts' framing; the recommended rewording is still an improvement.

**MATH-EQ215-NOTATION** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:215 (and 221)`

- **Claim:** In the intermediate gas-contribution equation, the derivative multiplied by xi_{m,j} is written with respect to moles n_j but must be with respect to concentration [n_j] to be consistent with both the upstream and downstream equations; additionally the (V/N)omega-dot_m term in Eq. gas_contrib is written unconditioned on j although dV/dn_j = 0 for surface-phase j.
- **Evidence:** From content.tex:121 the gas part is V d(omega-dot_m)/dn_j + (dV/dn_j) omega-dot_m. Using d(omega-dot)/dn_j = (1/V) d(omega-dot)/d[n_j] for gas-phase j (Eq. at line 166), this equals d(omega-dot_m)/d[n_j] + (V/N) omega-dot_m, which matches the final Eq. gas_contrib (line 221) with xi = 1. As printed, line 215 with xi = 1 gives d(omega-dot_m)/dn_j + (dV/dn_j) omega-dot_m - smaller than line 121 by the factor V in the first term. Also, N = sum of gas moles only, so dV/dn_j = RT/P = V/N holds only for gas-phase j; for surface j the V/N term should vanish, but Eq. 221 applies it to all columns. This is distinct from the author-verified per-contribution xi placement (which is correct and not flagged).
- **Recommendation:** Change the derivative in line 215 to d(omega-dot_m)/d[n_j] (or keep V d(omega-dot_m)/dn_j without xi and introduce xi only at line 221), and add the condition j <= G (or a delta factor) to the (V/N)omega-dot_m term.

**MATH-EQ1-MIXED-PHASE** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:81-84`

- **Claim:** The middle member of the energy equation (-sum h_k omega-dot_k / sum [n_k] c_p,k) is not equal to the mole form as written when the sums span both phases, because gas and surface terms carry different normalizations (per-volume vs per-area).
- **Evidence:** Line 83 defines N-script as 'the total number of species in both phases'. For gas species [n_k] = n_k/V and n-dot_k = V omega-dot_k, so multiplying numerator and denominator by V recovers the mole form; for surface species [n_k] = n_k/A and production is the per-area rate s-dot_k, so the required factor is A, not V. A single ratio of sums mixing kmol/m^3- and kmol/m^2-normalized terms is dimensionally inconsistent term-by-term, and the equality to -sum h_k n-dot_k / sum n_k c_p,k does not hold as an identity for the coupled system.
- **Recommendation:** Present only the mole-based form for the coupled gas-surface system, or restrict the concentration-based member to the gas-only case with a remark.

**CONS-SMALLEST-RXNS** [ADJUSTED] — `walker-thesis/surf-chem-paper/content.tex:321 vs 330 and 351`

- **Claim:** 'the smallest configuration has 15 species and 42 reactions' is internally inconsistent with Table 1: 29 (hydrogen gas) + 14 (reduced Pt subset) = 43 reactions, not 42.
- **Evidence:** Table row line 330: Hydrogen, 10 species, 29 reactions; caption line 351: 'a reduced 5-species, 14-reaction subset of the platinum mechanism'. Species: 10+5 = 15 (consistent). Reactions: 29+14 = 43 != 42. The largest configuration checks out: 7171+11 = 7182 species and 38324+24 = 38348 reactions. One of {42 in line 321, 14 in caption, 29 in table} must be wrong; which one is wrong should be settled against the mechanism files (data agent's scope).
- **Recommendation:** Recount from the shipped mechanism files and make line 321 and the Table 1 caption agree (likely '43 reactions' or a '13-reaction subset').
- **Verifier adjustment:** Inconsistency real (Table: 29+14=43 vs line 321's 42; species 10+5=15 ok; largest 7171+11=7182, 38324+24=38348 ok), but I settled it against the mechanism files: cantera-adaptive-testing/cantera_adaptive_testing/models/hydrogen-10-28.yaml has exactly 28 gas reactions (PyYAML count; filename agrees), and its surface-small phase declares 5 species from pt-small.yaml with reactions: declared-species — exactly 14 of pt-small.yaml's 24 reactions fall within the declared set (recounted). So line 321's '42' and the caption's '5-species, 14-reaction' are CORRECT; Table 1's Hydrogen row '29' is the error and should read 28. The finder's 'likely 43 reactions or a 13-reaction subset' recommendation is wrong.

**CONS-RESULTS-INTRO** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:359`

- **Claim:** The Results intro lists three analyses (approximations, performance, thresholding) but the section has four subsections, and the Conclusions say the analysis 'was divided into four separate parts'.
- **Evidence:** content.tex:359-362 names only sec:ra, sec:perf, sec:ta; sec:connector (Cross-Reactor Jacobian Terms, line 545) is a fourth Results subsection added in the re-baseline and is unlisted. content.tex:669 correctly lists four parts including 'the impact of cross-reactor Jacobian terms'.
- **Recommendation:** Add the cross-reactor Jacobian ablation to the list at line 359 with a reference to Section~\ref{sec:connector}.

**CONS-IGNITION-4E4** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:288`

- **Claim:** 'The problems were set up ... to produce similar ignition behavior for each model: an ignition event around 4e-4 s with steady state occurring around 1e-3 s' overreaches: it does not describe the network problem, whose sequential light-off extends to 112.6 ms.
- **Evidence:** content.tex:297-298: downstream network reactors are initialized with air and ignite 'in sequence ... well after the upstream reactor'; content.tex:536: the preconditioned solver resolves 112.6 ms of simulated time for the ten-reactor light-off. The 4e-4 s / 1e-3 s description matches only the well-stirred reactor (line 295). Data-side timing verification is the network agent's scope; the scoping of the sentence is the issue here.
- **Recommendation:** Restrict the sentence to the well-stirred reactor cases, e.g., 'The well-stirred reactor problems were set up ...', and note the network light-off scenario separately.

**ED-LIGATURE** [CONFIRMED] — `walker-thesis/surf-chem-paper/surf-chem-paper.tex:147`

- **Claim:** The keyword 'diﬀerential' contains a literal Unicode ff-ligature glyph instead of the letters 'ff', which breaks keyword search and indexing.
- **Evidence:** Byte inspection of line 147 (hexdump): 'Ordinary di' followed by bytes ef ac 80 (UTF-8 for U+FB00 LATIN SMALL LIGATURE FF), then 'erential equations'. Publisher keyword indexing and PDF text search on 'differential' will not match.
- **Recommendation:** Replace the ligature glyph with the two ASCII characters 'ff': 'Ordinary differential equations'.

**CONS-APPENDIX-REF** [CONFIRMED] — `walker-thesis/surf-chem-paper/surf-chem-paper.tex:164`

- **Claim:** The appendix says the companion document derives 'the coupled-reactor Jacobian summarized in Section \ref{sec:connector}', but sec:connector is the Results ablation; the coupled-reactor Jacobian is summarized in the unlabeled Methods subsection 'Coupled Systems of Reactors'.
- **Evidence:** \label{sec:connector} is attached to \sectionTwo{Cross-Reactor Jacobian Terms} at content.tex:545-546 (a Results ablation of coupling-term levels). The Jacobian itself (Eq. eq:netjac) is presented in Methods at content.tex:229-257, which carries no label. The trailing clause 'the cross-reactor flow-device and wall terms that are neglected there' fits the Methods neglect statement (line 255) more than the ablation, which selectively enables the flow-device terms; wall terms appear only as future work (line 561).
- **Recommendation:** Add a label (e.g., \label{sec:coupled-reactors}) to the Methods subsection and reword: '...the coupled-reactor Jacobian summarized in Section~\ref{sec:coupled-reactors} and analyzed in Section~\ref{sec:connector}...'.

**ED-SPELLING-BATCH** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:391 (and listed lines)`

- **Claim:** Batch of confirmed editorial defects: misspellings, a missing preposition, a garbled phrase, missing units, inconsistent spelling variants, and a double-punctuation slip.
- **Evidence:** All grep-confirmed in content.tex: 'precondtioner' in captions at lines 391 and 398; 'parameteric' at 612; 'in comparison direct solvers' missing 'to' at 479; 'leveraging a sparse system sparsity' garbled at 469; caption 643 'temperatures of 900-1600' lacks kelvin unit; caption 650 'a fixed Temperature of 1350' has mid-sentence capitalization and lacks kelvin unit; line 154 ends '],\label{eq:conc_surf}  \;,' after an earlier comma, rendering doubled punctuation; mixed 'behaviour' (489, 590) vs 'behavior' (50, 288, 293, 294, 442, 658); mixed 'clocktime' (291, 475, 479) vs 'clock time' (556, 579); wrapper line 163 'Github' should be 'GitHub'.
- **Recommendation:** Fix: 'preconditioner' (x2), 'parametric', 'in comparison to direct solvers', 'leveraging system sparsity', add \si{\kelvin} to both captions and lowercase 'temperature', remove the duplicated comma on line 154, standardize on American 'behavior' and one of 'clock time'/'clocktime', and 'GitHub'.

**MATH-N-COLLISION** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:141 (vs 234-236, 287, 520)`

- **Claim:** The symbol N is used with two meanings and is never defined for the first: total gas moles in Eqs. dci_dnj and gas_contrib, and number of network reactors in the Results; meanwhile Methods uses a third symbol, H-script, for the reactor count.
- **Evidence:** Line 141 introduces '(NRT)^2' and '(N delta_ij - n_i)/(VN)' with N = sum_{k=1}^{G} n_k implied by line 136 but never stated in prose; N reappears in Eq. gas_contrib (line 221) as (V/N). Then line 287 uses 'N identical constant-pressure reactors' and line 520 'the number of reactors, N', while Methods line 236 defines 'r_i ... of H-script total reactors' and sec:connector line 550 reverts to 'a network of H-script identical well-stirred reactors'. Also line 486 uses an undefined lowercase n ('n+1 right-hand-side evaluations') for system size.
- **Recommendation:** Define N = sum_{k=1}^{G} n_k (total gas-phase moles) after Eq. dci_dnj, and use a single symbol for the reactor count throughout (either N or H-script, not both); define n at line 486 or write 'one evaluation per state variable plus one'.

---

## Note findings

### WSR performance & thresholding (perf_ctdev / perf_ctdev_nosurf)

**WSR-14** [CONFIRMED] — **known-open** (already tracked in PAPER_STATUS §7) — `walker-thesis/surf-chem-paper/content.tex:638-661 (figs Phicontour_0.9_Butane.jpg, Tcontour_1350_Butane.jpg)`

- **Claim:** The butane parametric-contour figures and the conclusions drawn from them (lines 658-661, and 'equally likely to diminish as to improve' at 678) are still grounded on retired Feb-2025 fork-era data, unlike every other sec:ta element.
- **Evidence:** PAPER_STATUS.md section 7: 'Still fork-era. The Butane parametric contours (Phicontour_*, Tcontour_*) in sec:ta need a fresh sweep; not started.' The .jpg files in the paper figures dir are Aug 4 copies of fork-era output; no ct-dev butane-contour campaign exists in scripts/surf-journal. Note the qualitative headline ('equally likely to diminish as to improve') is independently supported by ct-dev WSR data: 122/270 (45%) of thresholded with-surface runs are slower than their unthresholded counterpart.
- **Recommendation:** Await the fresh ct-dev sweep the status doc already plans, or annotate the figures' provenance; the 45%/55% ct-dev statistic can back the diminish-vs-improve sentence in the meantime.

### Gas-phase approximations, sec:ra (approx_ctdev)

**RA-9** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:434`

- **Claim:** The ill-conditioning sentence has dependent/independent inverted: it says large changes in independent variables arise from small perturbations in the dependent variables, whereas the standard statement is that small perturbations in the inputs/data produce large changes in the solution.
- **Evidence:** For a linear solve Ax=b with large kappa(A), a small relative perturbation in b (the data) can produce a relative change in the solution x up to kappa(A) times larger. As written the sentence reverses which side is perturbed and which responds.
- **Recommendation:** Reword to 'see large changes in the solution from small perturbations in the data/right-hand side' (or drop the variable labels entirely).

**RA-10** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:373`

- **Claim:** The enumerated case order in the text differs from the bar order in all sec:ra figures: text case 2 is 'all except fall-off' (= include third-body) and case 3 is 'all except third-body' (= include fall-off), but the figures order the bars base, include fall-off, include third-body, include both.
- **Evidence:** approx_figures.py:31-33: CASES = ['0ep00', '0ep00-efo', '0ep00-etb', '0ep00-etb-efo'] with CASE_LABELS 'neglect third-body & fall-off', 'include fall-off', 'include third-body', 'include third-body & falloff'. A reader mapping 'case 2' onto the second bar group reads the wrong data. The enumeration itself does faithfully cover the four preconditioner variants run by approx_ctdev.py (plus the mass baseline), with enable_thirdbody/enable_falloff mapped to Cantera derivative settings skip-third-bodies/skip-falloff at model_base.py:540-541, so the study design claim is correct - only the ordering differs.
- **Recommendation:** Reorder the enumeration (swap items 2 and 3) to match the figures, or refer to cases by name rather than number.

### Reactor network / biodiesel EGR (biodiesel_egr_data)

**EGR-6** [CONFIRMED] — **known-open** (already tracked in PAPER_STATUS §7) — `content.tex:521-524`

- **Claim:** The fixed-step probe samples only the pre-ignition startup transient (t <= 4.0e-5 s), where per-evaluation preconditioner cost is elevated, so the 9.6-491.8 ratios are startup-region measurements — a caveat the text does not carry (its direction is at least conservative).
- **Evidence:** All probe end times sit at 3.28e-5 to 4.00e-5 s (precon) and 3.25e-9 s (mass) in sweep_results.json — far before ignition (~2e-4 s in the uniform-hot configuration; light-off completes at 112.6 ms). fixedstep_probe.json + PAPER_STATUS.md:414-446 show a 100-step probe at N=1 biases the arms (dense 0.90x cheaper, precon levels 1.3-2.2x dearer; composition-block cost 3.3x more per evaluation in startup) and "understat[es] preconditioner benefit" — consistent with, and reinforcing, line 524's own "understates the end-to-end advantage" claim (recomputed end-to-end advantage at N=10: 1.05e6 from the sweep's wall-per-simulated-second, 27x at the light-off scale). Also note line 522 compares this per-step ratio against fig:wsr_speed_only's end-to-end speed-ups — different metrics.
- **Recommendation:** Add a clause that the probe covers only the startup transient and that per-step ratios there understate (not overstate) the preconditioner's advantage, citing PAPER_STATUS's probe evidence; PAPER_STATUS sec 7 already tracks this.

**EGR-10** [CONFIRMED] — `content.tex:294 and content.tex:311`

- **Claim:** Line 294 says Figures wsr/egr-lightoff show "the general behavior of select species over time", but fig:egr-lightoff plots temperature, not species; its caption (line 311) also omits that the figure overlays two conditions (EGR on solid, EGR off dashed).
- **Evidence:** figures/biodiesel-n10-lightoff-temperature.pdf is generated by biodiesel_egr.py physics_figures_n10(), which plots per-stage T for both N10_egr20_full_final.json and N10_egr0_full_final.json (20 curves, solid vs dashed with an EGR on/off legend); paper PDF md5 c883bfb8... matches the generated file. No species appear in it.
- **Recommendation:** Say "select species (WSR) and per-reactor temperature (network)" at line 294, and add "for EGR ratios of 0.2 (solid) and 0 (dashed)" to the caption.

### Cross-reactor Jacobian terms, sec:connector (connector / connector_egr)

**CONN-4** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:593`

- **Claim:** The '16% slower' upper bound of the butane range is a mean-of-noisy-repeats artifact: the structurally identical twin level at the same cell ran 21% FASTER than direct.
- **Evidence:** The 1.1589 max ratio comes from flow-comp at egr=0.2, N=1, whose 5 repeats are [0.374, 0.994, 0.369, 0.368, 0.615] s (two outliers; median 0.374 -> ratio 0.80) against mass repeats [0.464-0.479] s; flow-comp-pcomp at the same cell — proven identical in Jacobian content (CONN-1) — is uniformly [0.368-0.376] s, ratio 0.794. The '28% faster' bound (0.7192 at egr=0.0, N=4, fcp; repeats 1.976-2.117 s vs mass 2.78-2.98 s) is robust. The claim as stated is faithful to the level-pooled means and errs in the conservative direction, so no correction is required, but the true spread is likely tighter than 'up to 16% slower'.
- **Recommendation:** Optionally soften to 'within about 20% of the direct solver in the worst case' or re-run the one noisy cell; at minimum be aware the upper bound rests on two outlier repeats.

**CONN-5** [CONFIRMED] — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:554 (Figure at 563-581)`

- **Claim:** Line 554 cites Figure fig:connector-steps as showing steps 'effectively identical ... for every model and network size tested', but the figure (and its caption) shows Isooctane only; the every-model claim is supported by the data, not the cited figure.
- **Evidence:** content.tex:567-568 includes only connector-steps-ratio-IsoOctane-n_reactors.pdf, captioned 'for Isooctane'. Per-model figures for Hydrogen/GRI/A2 exist in cantera-adaptive-testing/scripts/surf-journal/figures/ (Aug 8 11:35) but are not included in the paper.
- **Recommendation:** Either say 'Figure X shows this for Isooctane; the same holds for every model (max spread 2.5%)' or include the other panels.

**CONN-7** [CONFIRMED] — **known-open** (already tracked in PAPER_STATUS §7) — `/Users/anthony-walker/nrg-cantera-project/walker-thesis/surf-chem-paper/content.tex:596-599 (TODO)`

- **Claim:** STATUS CHECK on the running campaign the TODO waits for: stage 1 (N=1..9 exclude+mass on the paper's own network) is alive and roughly on schedule but ~36 h from completion; stage 2 (Decane1468) has not started; a PARTIAL extension of the recycle ablation to N=3 (both configs) is already supportable from disk, and the completed IsoOctane N=1..4 pilot grid is an uncited third supporting mechanism.
- **Evidence:** ps (2026-08-10 ~16:13): chain script PID 59835 + 'python connector_egr.py run_level exclude 5' PID 59848, elapsed 03:13:19 since the 12:59:47 launch (connector_egr_chain_run.log); live cell = [RL 14/36] N=4 egr=0.2 exclude, repeat 4/5 (run_one PID 13786, 8 min in). Newly completed since launch: N=3 egr=0.0 mass+exclude (5/5 each), N=4 egr=0.2 mass (5/5). 22 of 36 cells remain, dominated by mass at N=5..9 (PAPER_STATUS projects ~39 h stage-1 total from the measured mass power-law, exponent 2.14), so stage-1 completion lands ~Aug 12. connector_egr_decane1468_run.log is a 102-byte stub from an aborted 12:21 manual launch ('[P1 1/40] N=1 egr=0.2 mass: running 4 (have 1/5)'); connector_egr_decane1468_data/ holds only 6 single-repeat files from morning probing — stage 2 not started. On-disk now: exclude+mass complete (5 reps) at N=1..3 for BOTH egr ratios (exclude steps stay 265-274 while mass steps fall 652->577/607->627), plus N=4 egr=0.2 mass complete — enough to extend the paper's N=1,2 recycle claim to N=3 both configs today, but not to N=1..9. IsoOctane pilot: connector_egr_isooctane_data/ 200 files = 40/40 cells complete (log end 14:54), max four-level step spread 2.62% (egr=0.2, N=4: 235 vs 229) — consistent with and currently uncited alongside the 2.64%/3.6% bounds.
- **Recommendation:** Leave the TODO in place; when drafting, note the partial N<=3 extension is already verifiable, and consider citing the completed IsoOctane pilot (max spread 2.62%) alongside butane.

### Figures: provenance, captions, generators

**FIG-12-h2-outlier-hidden** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:616-628`

- **Claim:** The H2 behavior the text calls "decisive" (unthresholded 7x slowdown) is invisible in fig:total_bw because plot_box_threshold uses showfliers=False and 0.144 is the single point outside the whiskers.
- **Evidence:** H2's 19 speedups: 0.144, then 0.499-0.934; quartiles q1=0.708, q3=0.925, whisker floor 0.499; 0.144 is the only suppressed flier (performance.py:349 showfliers=False). The figure shows H2 spanning 0.499-0.934 only.
- **Recommendation:** Either enable fliers (or mark the 0.144 point) so the figure supports the paragraph at 627-630, or note in the caption that the unthresholded H2 point lies below the plotted whisker.

**FIG-13-13.8pct-metric-unreproduced** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:622 and 676`

- **Claim:** The "median model varies by 13.8% about its unthresholded value" statistic could not be reproduced from perf_ctdev.yaml under any of four natural metrics, and the metric is unstated.
- **Evidence:** Per-model max |speedup - unthresholded|/unthresholded: median 34.8% (excluding H2; 35.6% with); full spread (max-min)/unthresholded: median 40.1%; median |deviation|: 9.3% (excl H2) / 11.6% (all); std/unthresholded: median 11.6%. None equals 13.8%. PAPER_STATUS.md:111 quotes 13.8% from the recomputed quantities memo without defining the metric; the sentence it supports is separately contradicted for A2/JetA (see FIG-02).
- **Recommendation:** Recompute the statistic with an explicitly stated metric and state it in the text ("varies by X% (median over models of ...)"), or replace with the per-model spread range.

**FIG-14-orphan-figures** [ADJUSTED] — `walker-thesis/surf-chem-paper/figures/ (134 git-tracked files; 16 referenced)`

- **Claim:** 41 unreferenced files sit in figures/ root plus 79 more under figures/additional-results/, all committed; none of the 21-to-16 figure cut left a dangling reference, but the directory mixes fork-era, inert-surface-era, and cut ct-dev figures with the live set.
- **Evidence:** Orphans include fork-era Feb-19-2025 files (wsr-all-models.pdf, thresholds-{nab,performance,pfr,surf_fuel}-*.pdf, condition-*.pdf, {bw-speedup,clocktime,dax-speed-condition}-pfr-*.pdf, Hydrogen_0ep00_{plug_flow,well_stirred}_reactor.pdf, speed-up-perf-network_combustor_exhaust.pdf, series_reactor_diagram.pdf, parallel_reactors_diagram.pdf), inert-PlatinumLarge figures (Hydrogen_PlatinumLarge_0ep00_*.pdf, Aug 4), cut ct-dev figures (approx-{lin,nonlinear}_iters-*.pdf, dax-speed-condition-performance-*.pdf, biodiesel-n10-{densevsprecon,lightoff-hoptiming,lightoff-o2,numerics-convergence}.pdf), fork-era jet-*/series-*/nab-* plots, and stray non-figures (temp.py, speedups, network-derivation.aux). All 16 \includegraphics targets resolve; grep found no reference to any cut figure.
- **Recommendation:** Prune the fork-era and inert-era orphans (or move them to an archive/ subdir with a README) before submission; keep the cut ct-dev figures only if wanted for review responses. temp.py, speedups, and network-derivation.aux should not ship in a paper figures directory.
- **Verifier adjustment:** Substance confirmed: 134 git-tracked files under figures/ (55 root + 79 additional-results), 16 \includegraphics targets all resolve, no dangling reference to any cut figure, and the named fork-era/inert-era orphans (wsr-all-models.pdf, thresholds-*, condition-*, Hydrogen_0ep00_*, jet-*/series-*/nab-*, Hydrogen_PlatinumLarge_*, cut ct-dev biodiesel/approx panels, temp.py, speedups) all present. Corrections: root holds 56 files on disk, so 40 (not 41) are unreferenced, of which 39 are tracked; and network-derivation.aux is UNTRACKED, so 'all committed' is off by that one file (network-derivation.png is a tracked orphan).

**FIG-15-legacy-filename-reuse** [CONFIRMED] — `walker-thesis/surf-chem-paper/figures/bw-speedup-performance-well_stirred_reactor.pdf, speed-up-pfr-well_stirred_reactor.pdf`

- **Claim:** Two fresh ct-dev figures were renamed into fork-era naming schemes, inviting provenance confusion: the bw box plot carries the retired 'performance' campaign's name, and the gas-only WSR speed-up figure carries a 'pfr' prefix.
- **Evidence:** Paper bw-speedup-performance-well_stirred_reactor.pdf (Aug 9 11:51) is byte-identical (md5 9ef40672444dffdeeeb618851d6ddf1e) to scripts/surf-journal/figures/bw-speedup-perf_ctdev-plug_flow_reactor.pdf; wsr_figures.py:55 hardcodes out='figures/speed-up-pfr-well_stirred_reactor.pdf' for the perf_ctdev_nosurf data. Genuinely fork-era files with near-identical names (thresholds-performance-well_stirred_reactor.pdf, bw-speedup-pfr-well_stirred_reactor.pdf, both Feb 19 2025) sit in the same directory. Content of both paper copies verified fresh; naming only.
- **Recommendation:** Rename the paper copies to the perf_ctdev naming (updating the two \includegraphics lines) or delete the same-named fork-era orphans, so filename never implies fork-era provenance.

### Table 1, mechanisms, bibliography

**T1-10** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:341`

- **Claim:** Isooctane row cites mehl_chemical_2009; this cannot be confirmed from the mechanism file, which carries no source header.
- **Evidence:** ic8-874-6864.yaml has an empty description (input-files: ic8_ver3_mech.cti). LLNL distributes iso-octane version 3 with the same Mehl et al. PCI 33 (2011) 193-200 attribution that the sibling n-heptane ver. 3.1 and gasoline-surrogate ver. 1.0 files carry in their headers, which would point to mehl_kinetic_2011 instead; the 2009 techreport (mehl_chemical_2009) is the same lineage, so the current citation is defensible but unverifiable from the repo.
- **Recommendation:** Author to confirm the intended source for ic8 ver. 3; if it is the PCI 2011 paper, cite mehl_kinetic_2011 for consistency with the n-Heptane row.

**T1-11** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:333`

- **Claim:** The NOx-extended Jet A row cites only the base HyChem papers (wang_physics-based_2018, xu_physics-based_2018), which do not describe the NOx submechanism.
- **Evidence:** jetA-detailed-NOx-203-1589.yaml was converted from 'A2NOx.cti' (the Stanford HyChem A2 model with an appended NOx submechanism, 201 sp/1589 rxn vs base A2's 119/841). HyChem papers I (Combust. Flame 193:502-519) and II (193:520-537) cover the base A2 model only; no NOx-extension source is cited anywhere in the paper, and the repo carries no provenance for the NOx block.
- **Recommendation:** Consider adding the citation for the HyChem NOx extension (or a footnote that the NOx block is the distributed Stanford A2NOx model) so the row's provenance is complete.

### Mathematics, internal consistency, editorial

**NOTE-COMPANION-NOTATION** [CONFIRMED] — `walker-thesis/surf-chem-paper/network-derivation.tex:64-78`

- **Claim:** The companion Network Derivation document uses a different notation set from the paper, including a direct symbol clash on R-script.
- **Evidence:** network-derivation.tex: \def\gasspecies{\lambda}, \def\surfspecies{\mu}, \def\nspecies{\Psi}, \def\nreactions{\Phi}, \def\nreactors{\mathcal{R}}; paper wrapper surf-chem-paper.tex:54-59: \def\nreactions{\mathcal{R}}, \def\gasspecies{\mathcal{G}}, \def\surfspecies{\mathcal{S}}, \def\nspecies{\mathcal{N}}. So R-script means 'total reactions' in the paper and 'number of reactors' in the companion; the companion also writes surface states as s_{G+1}..s_mu vs the paper's n_{G+1}..n_ell. PAPER_STATUS sec 7 records the lambda->G substitution in content.tex was a rename, not a correction. The companion exists and compiles (network-derivation.tex, 31864 bytes; PDF dated Aug 4).
- **Recommendation:** Add a one-line notation correspondence table to the companion (or harmonize its macros with the paper) before submission, prioritizing the R-script clash.

**NOTE-RELATED-WORKS** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:30`

- **Claim:** Section heading 'Related Works' departs from the standard 'Related Work'.
- **Evidence:** \sectionOne{Related Works} at content.tex:30; 'Related Work' is the conventional uncountable form in engineering venues.
- **Recommendation:** Rename to 'Related Work'.

**NOTE-REVIEWER-MACHINERY** [CONFIRMED] — `walker-thesis/surf-chem-paper/surf-chem-paper.tex:41-51`

- **Claim:** Commented-out reviewer-color machinery and a no-op \revised macro remain in the wrapper of a preprint that uses none of it.
- **Evidence:** Lines 41-47 define five reviewer colors; lines 49-50 are commented-out \revised/\former definitions; line 51 defines \revised as a pass-through. Grep of content.tex finds zero uses of \revised or \former. Harmless to compilation but revision-cycle clutter in a clean submission.
- **Recommendation:** Delete the reviewer-color block and the \revised/\former definitions (or leave as-is until a revision cycle actually needs them - author's call).

**NOTE-INTEGRATOR-UNNAMED** [CONFIRMED] — `walker-thesis/surf-chem-paper/content.tex:271`

- **Claim:** The paper never names the integrator (CVODES/SUNDIALS) anywhere in the body, although the wrapper defines \sundials/\cvodes macros and line 271 refers to 'the backward differentiation formula used to obtain a particular order'.
- **Evidence:** Grep for cvode/sundial (case-insensitive) over content.tex returns zero body mentions; the solver identity is implied only via Cantera and PGMRES (line 66). The BDF beta coefficient at line 271 is CVODES-specific. For reproducibility the integrator and version deserve one sentence, e.g., in Section sec:test-probs alongside the Cantera commit (line 290).
- **Recommendation:** Add 'time integration uses the BDF method of CVODES from SUNDIALS~\cite{...}' where the solver stack is first described.

**NOTE-TODO-BLOCK** [CONFIRMED] — **known-open** (already tracked in PAPER_STATUS §7) — `walker-thesis/surf-chem-paper/content.tex:596-599`

- **Claim:** A % TODO comment remains in the source: extend the recycle-network ablation from N=1,2 to N=1..9 and possibly cite the Decane1468 proxy grid.
- **Evidence:** Comment block at content.tex:596-599 references the connector_egr.py campaign. PAPER_STATUS.md sec 7 tracks this as open work: connector_egr phase 1 stopped at cell 22/40, resume blocked on select_optimal() ranking bug, level choice since settled by the Butane pilot on the complete N=1..4 grid.
- **Recommendation:** No action for the auditor; resolve or delete the comment when the campaign lands, per PAPER_STATUS sec 7.

**NOTE-GASROW-ASM** [CONFIRMED] — **known-open** (already tracked in PAPER_STATUS §7) — `walker-thesis/surf-chem-paper/content.tex:223-227`

- **Claim:** Under the (correct) per-contribution reading of xi_{m,j}, the A*s-dot_m coupling on gas-phase rows is not written down anywhere in the summed contribution equation - a real, measured coupling awaiting an author scoping decision.
- **Evidence:** Eqs. surf_contrib and gas_contrib are each row-restricted, so the sum at lines 224-226 never expresses the surface-production term on gas rows. PAPER_STATUS.md sec 7 ('Open, needs the author'): finite-difference probe gives d(n-dot_CO2)/d(n_CO2(S)) = 6.46002514e11 (ptcombust, A=1e-4, V=1e-6), stable to 9 figures across three step sizes, existing only through adsorption.
- **Recommendation:** Author decision per PAPER_STATUS sec 7: either scope Eq. (overall contribution) to the written terms or state the gas-row surface term explicitly. Reported as known-open, not a new discovery.

**NOTE-UNSTATED-APPROX** [CONFIRMED] — **known-open** (already tracked in PAPER_STATUS §7) — `walker-thesis/surf-chem-paper/content.tex:118 (Eqs. at 141 and 221)`

- **Claim:** The (V/N)omega-dot_m term of Eq. gas_contrib and the -n_i/(VN) piece of Eq. dci_dnj are absent from the shipped Cantera preconditioner assembly, but the paper states only the third-body and fall-off approximations.
- **Evidence:** PAPER_STATUS.md sec 7 ('Also unstated'): adding the term back breaks an otherwise machine-precision match; it is rank-one dense in the species columns and IdealGasConstPressureMoleReactor.cpp has the molarVol line commented out for that reason. content.tex:118 lists only third-body and fall-off contributions as neglected in the preconditioner.
- **Recommendation:** Add one sentence at line 118 (or after Eq. gas_contrib) stating that the mole-fraction-normalization terms (V/N)omega-dot_m and -n_i/(VN) are also omitted from the preconditioner to preserve sparsity. Reported as known-open, not a new discovery.

---

## Cross-dimension duplicates

Independent agents converged on these; treat each pair/triple as one issue:

- WSR-04 / FIG-01 — plot_box_threshold species-count pooling bug
- WSR-02 / FIG-02 — threshold-never-flips-benefit claim false for A2 (and JetA)
- WSR-03 / FIG-05 — undisclosed best-of-19-thresholds basis in sec:perf
- WSR-08 / CONS-ABS-7PCT — abstract "slowed by 7%" lacks its best-threshold condition
- WSR-12 / CONS-ABS-RHO — abstract size-dependence sentence vs rho=0.94
- RA-1 / CONS-CONCL-5PCT — stale "~5%" tuning figure in Conclusions
- RA-3 / MATH-COND-DEF — condition-number defined as quotient instead of product
- RA-7 / FIG-04 — steps-ratio caption/text inverted vs plotted quantity
- RA-9 / MATH-COND-DEPVARS — ill-conditioning sentence wording
- T1-01 / EGR-9 / CONS-SMALLEST-RXNS — Hydrogen row 29 vs actual 28 reactions
- WSR-09 / FIG-13 / CONS-13PCT — the 13.8% statistic: metric undefined / conclusion rounds to 13%
- WSR-14 / FIG-06 — fork-era Butane contour figures (known open)
- EGR-2 / CONS-IGNITION-4E4 — line 288 ignition-timescale claim overreaches for the network
- CONN-5 / FIG-09 — every-model claim cited to an Isooctane-only figure
- CONN-6 / CONS-APPENDIX-REF — appendix points sec:connector at the wrong section
- NOTE-TODO-BLOCK / CONN-7 — TODO block awaiting the running connector_egr campaign

---

## Verified correct (checked_ok)

Every quantitative claim in the audited sections was placed in exactly one bucket: a finding above, or this list.
Spot-checks of these entries by the verifiers found no errors.

### WSR performance & thresholding (perf_ctdev / perf_ctdev_nosurf)

- Speed-up range 'from 0.93 to 52' (content.tex:480): recomputed 0.934-51.952 from perf_ctdev.yaml (mass runtime / best-of-19-thresholds runtime per model, plug_flow_reactor) — matches the figure's basis exactly (see WSR-03 for the disclosure issue)
- Gas-only range '0.91-44.5' (content.tex:481): recomputed 0.913 (GRI, at 1e-03) to 44.471 (TwoMethylnonadecanePt) from perf_ctdev_nosurf.yaml, best-threshold basis
- Isobutene 3.6 -> 11.0 (content.tex:481): recomputed 3.559 (nosurf) -> 10.971 (surf); methyl-decanoate blend 30.3 -> 52.0: recomputed 30.282 -> 51.952
- Median surface-attach runtime factors, direct 2.18 vs precon 1.63 (content.tex:484): recomputed 2.182 and 1.630 (precon at best thresholds) across 15 models from both YAMLs
- Median surface-attach steps factors 1.28 vs 1.17 (content.tex:486): recomputed 1.281 (mass) and 1.167 (precon best); error-test failures 1.46 vs 1.13: recomputed 1.463 and 1.133; Jacobian reassemblies 1.30: recomputed 1.298 (mass jac_evals ratio)
- 'Attaching the surface slows both solvers' (content.tex:484): all 15 models have factor > 1 for both (mass min 1.43, precon-best min 1.21)
- Largest-eigenvalue median factor 0.98 (content.tex:490): recomputed 0.980 at best thresholds (but see WSR-11 for the per-model spread)
- Crossover bracket 15-64 total species (content.tex:491): Hydrogen+Pt = 10+5 = 15 species at 0.934 < 1; GRI+Pt = 53+11 = 64 at 1.917 > 1, in the figure's best-threshold basis (threshold-0 caveat noted in WSR-03)
- Spearman rho = 0.83, 0.77, 0.94 (content.tex:516): recomputed 0.829 (condition vs speed-up), 0.768 (condition vs species), 0.936 (speed-up vs species), condition taken at best threshold with surface as in wsr_figures.py
- Linear clocktime scaling for the preconditioned approach (content.tex:470, fig:clocktime): log-log slope of precon runtime vs total species = 1.07 (R^2 = 0.89) — linear is defensible; mass slope 1.76, consistent with the figure's O(n^2) guide line
- Hydrogen thresholding story (content.tex:628-630): unthresholded speed-up 0.1444 = 6.95x slower ('nearly 7 times'); best threshold 1e-10 recovers 0.9337 ('0.93'); 1e-10 is not the best threshold for any other model (per-model best tokens: 1e-01 to 1e-10, all different from H2's only by coincidence check — no other model's best is 1e-10 except Toluene/NHexadecanePt/TwoMethylnonadecanePt; strictly, '1e-10 is not best for any other model' is wrong for those three — but their curves are flat there, within 6% of their own best; treated as within rounding of the claim's intent
- Abstract 'up to 52 times' and 'spanning 15 to 7182 total species' (surf-chem-paper.tex:138-139): recomputed max 51.952; totals span 15 (Hydrogen+Pt) to 7182 (TwoMethylnonadecanePt+Pt = 7171+11)
- 'each individual case was run as an isolated process ... every reported clocktime is the mean of five repeats' (content.tex:291): all 600 WSR entries used (300 surf + 300 nosurf, 15 models x 20 variants) have nruns=5 in the committed YAMLs; perf_ctdev.py runs each repeat as an isolated subprocess and combine() averages runtime over repeats
- Conclusions 'speed-ups up to 52 times for a single reactor' and 'maximum slow down in the smallest model' (content.tex:671): max 51.952 (MethylDeconateNHeptanePt); Hydrogen is the minimum in both bases (0.934 best / 0.144 th0)
- Conclusions 'recovered a nearly sevenfold slowdown to near-parity' (content.tex:677): same numbers as content.tex:628, verified (6.95x -> 0.934)
- Conclusions 'equally likely to diminish as to improve performance' (content.tex:678): 122/270 (45%) of thresholded with-surface runs are slower than their model's unthresholded run, 55% faster; gas-only 43%/57% — supported (though the paper grounds it on the fork-era butane contours, see WSR-14)
- Conclusions 'Thresholding varied the speed-up of the median model by approximately 13%' (content.tex:676): consistent with recomputed 13.3-13.5% under median-deviation definitions (see WSR-09 for the precise-definition issue on the 13.8% in sec:ta)
- 'adding the catalytic surface increases the speed-up for most models' with 'largest gains in the mid-to-large models' (content.tex:481): gain ratio > 1 for 11 of 15 models; largest gains IsoButene 3.08x (504 sp), IsoOctane 2.52x (885 sp), NHeptane 2.19x (665 sp)
- All four WSR paper figures are byte-identical (md5) to the ct-dev outputs of wsr_figures.py / performance.py:plot_box_threshold generated from perf_ctdev(.nosurf).yaml — no Feb-2025 fork-era file grounds any WSR figure except the butane contours (WSR-14); the harness problem key 'plug_flow_reactor' is in fact a flow-through 0-D CSTR (reservoir -> MassFlowController -> IdealGasConstPressureMoleReactor -> PressureController, model_base.py:872-931), so labeling it a well-stirred reactor in the paper is correct
- '15 gas-phase models and the platinum surface model' (content.tex:467): both campaign files contain exactly the 15 named models x 20 variants = 300 cells each

### Gas-phase approximations, sec:ra (approx_ctdev)

- content.tex:406 - A2/A3/C5 WSR speedups span 1.0744-2.0909 ('between 1.07 and 2.09' correct) and C1 is <1 in all four cases (0.8066, 0.5685, 0.5068, 0.4909); recomputed as mass_runtime/case_runtime from approx_ctdev.yaml
- content.tex:407 - steps ratio within-model spread across the four cases is 0.15% (C5), 0.41% (A2), 2.68% (C1), 2.97% (A3) - 'at most a few percent' correct - while speed-up spreads are 16.9-64.3% - 'tens of percent' correct (approx_ctdev.yaml)
- content.tex:371 and 459 - reaction composition: Cantera 4.0.0a2 classification of a2/a3/c1-119-841.yaml gives 763/841 = 90.7% elementary (Arrhenius), 16/841 = 1.90% three-body, 62/841 = 7.37% falloff (c5-119-843: 766/843 = 90.9%, 16, 61 = 7.24%) - matches 'approximately 91% / 2% / 7%'. Note a naive count of explicit 'type: three-body' entries gives only 9 (1.07%); the 16 includes implicit '+ M' reactions, so the paper's 2% is right on the authoritative count
- content.tex:445 - iteration ranges exact: C1 lin {3201,3201,3202,3259} -> 3201-3259, nonlin {1888,1888,1856,1897} -> 1856-1897; C5 lin {2739,2739,2773,2744} -> 2739-2773, nonlin {1495,1495,1492,1492} -> 1492-1495; C1 is the max and C5 the min of the four models in both counts, with A2 (2884-2936 / 1584-1588) and A3 (3000-3081 / 1611-1658) between (approx_ctdev.yaml)
- content.tex:448 - sparsity: base cases 80.85-81.14% ('about 81%'), third-body-including cases 42.03-53.69% ('between 42% and 54%'); base->include-fall-off sparsity identical to the digit for all four models (approx_ctdev.yaml nonzero_elements/total_elements, same formula as approx_figures.py:56)
- content.tex:443/445 ordering claim - condition number orders C1 > A3 > A2 > C5 in all four cases and speed-up orders C5 > {A2,A3} > C1 in all four cases (A2/A3 swap by 0.7% in the etb-efo case only, within noise), so 'C1 worst/slowest, C5 best/fastest, A2 and A3 between' holds
- content.tex:450 - neglect-both is the fastest case for A2 (1.2840), A3 (1.2639), and C1 (0.8066); content.tex:452 - C5's fastest case is the fully exact preconditioner at 2.0909 -> '2.09' (approx_ctdev.yaml)
- content.tex:456 - 19% (A2, computed 19.5%) and 64% (C1, computed 64.3%) confirmed under (max-min)/min; A3, omitted from the sentence, computes to 16.9% (only C5's 41% is wrong - finding RA-2)
- content.tex:460 - largest-mechanism spot check (Cantera 4.0.0a2): ic8-detailed-2768-11850.yaml three-body 0.19% + falloff 0.39% = 0.58%; c3-nh3-5044-22161.yaml 0.38% + 0.61% = 0.99%; c3-mech-v3-3761-16522.yaml 0.47% + 0.69% = 1.16% - supports 'diminishes to a fraction of a percent' (each class individually <0.7% in all three; only the combined c3-mech-v3 figure marginally exceeds 1%)
- content.tex:372-378 - the four preconditioner cases match approx_ctdev.py VARIANTS exactly (threshold=0.0 throughout, i.e. 'without thresholding' at line 369 confirmed; mass direct baseline plus base/+thirdbody/+falloff/+both), and enable_* flags verifiably control Cantera's skip-third-bodies/skip-falloff derivative settings (model_base.py:540-541); WSR is the plotted problem (approx_figures.py:34), matching line 379
- content.tex:415 figure caption - 'condition number of the preconditioner at the end of the integration' matches the implementation: np.linalg.cond of the preconditioner matrix captured in get_numerical_stats after integration (model_base.py:563-575)
- content.tex:370 - models nearly identical in size, differing fuel: 119 species each; 841/841/841/843 reactions; fuels POSF10325 (A2), POSF10289 (A3), POSF11498 (C1), POSF12345 (C5) (approx_ctdev.yaml thermo blocks)
- content.tex:515-517 and 540-541 back-references to sec:ra are consistent with the data: among the four near-identical-size models the most ill-conditioned (C1) is the one whose performance departs (only model slower than direct), and models of identical size do differ in performance with conditioning/sparsity
- Provenance: approx_ctdev.yaml is complete and current - 20 cases x 2 problems, all 40 cells nruns=5, zero FAILED lines in approx_ctdev_run.log, run date 2026-08-08 (config date stamps), produced in ct-dev env with Cantera 4.0.0a2 at submodule commit 9fade70c7; NOT Feb-2025 fork data. All six approx-*.pdf figures regenerated 2026-08-09 and md5-identical between scripts/surf-journal/figures/ and walker-thesis/surf-chem-paper/figures/

### Reactor network / biodiesel EGR (biodiesel_egr_data)

- Cost-per-step ratio 9.6 at N=1 and 491.8 at N=10 (content.tex:522, fig annotations): recomputed from biodiesel_egr_data/sweep_results.json as (mass wall/100)/(precon wall/500) = 9.638 and 491.848; full N=1..10 series 9.64, 22.67, 42.21, 65.88, 95.61, 136.82, 187.17, 245.31, 406.26, 491.85 — strictly monotone (no non-monotonicity in the figure), with one disproportionate jump N=8->9 (mass wall 946.5->1663.2 s, 1.76x for a 1.125x size increase).
- Per-step normalization is genuinely wall/steps: sweep_results.json records steps==runsteps for every cell (500 precon, 100 mass) and biodiesel_egr.py paper_figures()/plot_sweep() compute 1000*wall/steps; figure biodiesel-scaling-speedup.pdf annotates speedup[0]=9.6x and speedup[-1]=491.8x from these exact values.
- Probe end times (content.tex:524): precon_n10 t_end=3.4776e-5 s (~3.5e-5, and all N sit in 3.28e-5..4.00e-5) and mass_n10 t_end=3.2504e-9 s (~3.3e-9, constant across N); ratio 1.070e4 = "roughly four orders of magnitude less" as a time-reached statement (see EGR-5 for the step-budget nuance) — sweep_results.json.
- "Understates the end-to-end advantage" (content.tex:524): confirmed directionally — wall-clock per simulated second at N=10 favors precon by 1.05e6 (sweep) and by 27.3x wall for 19.5x more simulated time even at the dense log's end (light-off runs); both far above the 491.8 per-step ratio; mean step-size ratio 2139.8x also supports "takes much larger steps".
- N=10 light-off precon numbers (content.tex:534, 536): N10_egr20_full_final.json gives wall_clock_s=4347.51 s = 72.46 min ("approximately 73 minutes"; 72.5 would be tighter), solver_steps=17102 exactly, final_time_s=0.112645 s = 112.6 ms, last_stage_ignite_time_s=0.10933 s — and all ten stages crossed 1500 K, confirming "propagating ignition through all ten reactors".
- Direct-solver checkpoint numbers (content.tex:536): N10_egr20_mass_partial.json last record: wall 81504.62 s = 22.640 h ("22.6 h"), 4002 steps, t=0.8434 ms ("0.84 ms"); 81504.6/4347.5 = 18.75 = "roughly nineteen times the preconditioned solver's total runtime"; the 143 s figure matches records[0].wall_s=143.35 (see EGR-8 for attribution nuance, EGR-4 for the run continuing past this checkpoint).
- "Identical problem" for the N=10 dense-vs-precon comparison (content.tex:535): both log headers show n_stages=10, egr_ratio=0.2, wall_u=0.0, mdot_fresh=4.0, v_stage=0.1, a_cat=0.2, ignite_T=1500, cold_downstream — only max_steps caps differ (physics-irrelevant).
- Per-step growth characterization (content.tex:523): direct per-step cost grows 54.25 -> 22964.5 ms from N=1 to 10 (~N^2.6, "steeply"), preconditioned 5.63 -> 46.69 ms (~N^0.9, near-linear, "retains most of its structure") — sweep_results.json.
- "Up to ten times the number of gas-phase variables" (content.tex:322): n_vars 3799 -> 37990 (precon) and 3800 -> 38000 (mass), exactly 10x — sweep_results.json n_vars keys.
- Network pairing (content.tex:319): biodiesel_egr.py uses MethylDeconateNHeptanePt (3787 species / 10264 reactions, matching the Table 1 row at content.tex:345) + PlatinumSmallLC (11 sp / 24 rxn); "one of the largest gas-phase models" holds (second largest after 2-methyl-nonadecane's 7171).
- Smallest/largest configuration totals (content.tex:321): 15 species / 42 reactions = hydrogen gas (10 sp / 28 rxn, verified in hydrogen-10-28.yaml) + the caption's 5-species/14-reaction Pt subset; 7182 species / 38348 reactions = 7171+11 and 38324+24, consistent with Table 1 (see EGR-9 for the table's 29-vs-28 slip).
- Abstract network sentences (surf-chem-paper.tex:137,140): "up to ten coupled reactors" and "cost per integrator step falls by a factor of nearly 500" (491.85) check out; "a simulation the direct solver cannot practically finish" is supported — after 33 h the dense run had 5.78 of 112.6 ms with stage 2 only just igniting, extrapolating to >1 week more.
- Conclusions network sentence (content.tex Conclusions, "reduction in cost per integrator step of nearly 500 times for a ten-reactor network"): matches 491.85; "performance improves substantially, and consistently, as the number of coupled reactors grows" (content.tex:539) is supported by the strictly monotone ratio series.
- fig:egr-scaling caption (content.tex:529) accurately describes the quantity plotted: ratio of direct to preconditioned wall-clock cost per integrator step vs N from a fixed-step probe.
- Provenance: both paper network figures are byte-identical (md5) to the surf-journal-generated files (biodiesel-n10-lightoff-temperature.pdf c883bfb8..., biodiesel-scaling-speedup.pdf b79e4bfd...), built Aug 8-9 2026 from ct-dev campaign data dated Aug 7-8 2026 (biodiesel_egr_data/); no Feb-2025 fork-era file (performance.yaml, series.yaml, jth.db, ...) feeds any audited claim.
- Light-off front qualitative claims (content.tex:297-298, caption 311): only stage 1 initialized with reactants, stages 2-10 with air at 500 K (trajectory_autostop.py cold_downstream=True; model_base.py:1625-1626), ignition propagates strictly in sequence via flow, "well after the upstream reactor" (>=5.9 ms gaps) — verified in N10 hop-time data (near-constancy nuance in EGR-7).

### Cross-reactor Jacobian terms, sec:connector (connector / connector_egr)

- connector.yaml grid (content.tex:551-552): exactly 144 combined cases = {Hydrogen, GRI, A2, IsoOctane} x 4 levels x N=1-10 (1-6 for IsoOctane), no incomplete cells, nruns=5 everywhere (scripts/surf-journal/connector.yaml, built Aug 8 2026 from connector_data/ — ct-dev era, no Feb-2025 fork data involved)
- Step-spread <= 2.5% (content.tex:554): recomputed max four-level spread over all 36 (model,N) cells = 2.4823% at IsoOctane N=1 (282 vs 289 steps) [connector.yaml numerical.steps]
- IsoOctane 'factor of ten' N=1->6 with species dependence (content.tex:556): flow-comp runtime 11.0716 s -> 110.7339 s = 10.002x (flow-comp-pcomp 10.74x); confirms PAPER_STATUS's correction of the earlier 'over twelve' draft — 12.24 is the flow-comp/exclude ratio AT N=6, not the N-growth factor [connector.yaml]
- Exclude-level clocktime change < 20% over N=1..6 for IsoOctane (content.tex:556): 7.6642 s -> 9.0501 s = +18.1%, and every intermediate N stays below (+2.8/+6.6/+16.9/+17.5%) [connector.yaml]
- 'Negligible for Hydrogen (10 species) to roughly two for A2 (119 species)' (content.tex:557): flow-comp/exclude at N=10 — Hydrogen 0.94x (fcp 1.01x), GRI 1.21x, A2 2.17x (fcp 2.40x); species counts from data: hydrogen-10-28.yaml gas_species=10, a2-119-841.yaml gas_species=119 [connector.yaml]
- Sparsity reduction, particularly at low reactor counts (content.tex:558): exclude -> flow-comp preconditioner sparsity at N=1: A2 78.49% -> 2.49% (nnz 3098 -> 14042/14400), IsoOctane 97.54% -> 0.57%, Hydrogen 29.75% -> 9.09%; at max N the reduction is much milder (A2 N=10: 97.91% -> 81.58%) [connector.yaml numerical.nonzero_elements/total_elements]
- n_reactors configuration matches text (content.tex:550-552): series chain with first reactor at T=1000 K, phi=1 and downstream reactors reset to 300 K air (ignition propagates downstream); IsoOctane (874 sp) is indeed the most expensive model tested [model_base.py:2039-2057, connector.yaml runtimes]
- Recycle ablation setup (content.tex:587-588): MethylDeconateNHeptanePt (md-nc7-pt-3787-10264-24.yaml, 3787 sp) + PlatinumSmallLC (11 sp/24 rxn), the same pairing as sec:perf's driver biodiesel_egr.py and Table p2:t1:mechanisms row (3787/10264); egr_ratio 0.2 and 0.0 both present at N=1,2 with all four levels x 5 reps; egr=0 path never instantiates the recycle MassFlowController (model_base.py: 'mfc_recycle = ... if mdot_recycle > 0 else None')
- Recycle step-spread 'at most 2.64%' (content.tex:589): recomputed max over the 4 (N, egr) combinations = 2.6415% at egr=0.2 N=2 (272 vs 265 steps); other cells 1.13/0.37/1.13% [connector_egr_data/ raw files; combined connector_egr.yaml agrees]
- '6.9 to 12.0 times slower than the direct solver' (content.tex:590): pooled over the two composition-enabled levels, min = 259.72/37.81 = 6.869 (egr=0.2 N=1 fcp; mass baseline is the mean of all 8 valid repeats) and max = 1945.80/161.96 = 12.014 (egr=0.2 N=2 fcp) — 6.9 and 12.0 are correct to rounding; PAPER_STATUS's own table values (11.8/11.9) are the stale subset, the paper is the more accurate [connector_egr_data/ raw repeats: fcp egr20n2 = 1901.94/1958.26/1915.52/2052.57/1900.71 s]
- Butane pilot scope (content.tex:592): full four-level ablation + mass baseline over N=1..4 in both flow configurations, 40/40 cells x 5 repeats, zero failures; butane-230-2461.yaml gas_species = 230 as stated; same 11 sp/24 rxn Pt surface as the MD pairing [connector_egr_butane_data/]
- Butane step agreement 'within 3.6%' (content.tex:593): recomputed max four-level spread = 3.5714% at egr=0.2 N=3 (232 vs 224 steps) [connector_egr_butane_data/]
- Butane cost bounds '28% faster to 16% slower' (content.tex:593): min ratio 0.7192 (28.1% faster) at egr=0.0 N=4 flow-comp-pcomp; max ratio 1.1589 (15.9% slower) at egr=0.2 N=1 flow-comp — both bounds reproduce exactly (but see CONN-4 for the fragility of the upper bound)
- Methods claim (content.tex:256): consistent with the section's data — convergence unaffected (<=2.5% feed-forward, <=2.64% recycle, <=3.6% butane) while the added terms raise cost with mechanism size, up to 12x slower than even the direct solver at 3787 sp
- Feed-forward block-triangular argument (content.tex:584): structurally sound for these networks — downstream state cannot feed back upstream because the stage-to-stage PressureControllers' delta-P is pinned by constant-pressure reactors, so mdot is exactly constant and coupling is one-directional; the recycle MFC is what closes the cycle [model_base.py:2051-2057, 1543ff; cantera flowControllers.cpp]
- Paper figures are fresh ct-dev re-plots: figures/connector-steps-ratio-IsoOctane-n_reactors.pdf and connector-clocktime-IsoOctane-n_reactors.pdf (paper copies Aug 8 12:35) are byte-size-identical to the harness versions regenerated Aug 8 11:35 from connector.yaml (combined Aug 8 11:24 from Aug-2026 connector_data)
- Conclusions (content.tex:669) and abstract: the only connector mention in Conclusions is the qualitative 'four separate parts ... impact of cross-reactor Jacobian terms' (consistent); the abstract contains no connector-specific quantitative claim to check

### Figures: provenance, captions, generators

- All 16 \includegraphics targets in content.tex (lines 70,302,310,390,397,414,421,474,499,506,528,567,574,616,642,649) exist in surf-chem-paper/figures/; wrapper surf-chem-paper.tex adds none
- 13 referenced figures that also exist under scripts/surf-journal/figures/ are md5-identical to the paper copies (approx-* x4, connector-*-IsoOctane x2, biodiesel-n10-lightoff-temperature, biodiesel-scaling-speedup, clocktime/speed-up-performance, speed-up-pfr, Hydrogen_PlatinumSmall WSR) — no case where the surf-journal copy is newer than the paper's copy
- integration.pdf (content.tex:70) confirmed a hand-drawn solver flowchart (direct vs PGMRES branches), no campaign data — Feb 2025 mtime exempt
- fig:egr-scaling: cost-per-step ratios recomputed from biodiesel_egr_data/sweep_results.json (1000*wall/steps, mass/precon, 100 vs 500 fixed steps): N=1 9.6, N=10 491.8 — matches figure annotations, caption, and text (content.tex:521); y-label 'Cost per step ratio (mass / precon.)' matches caption's 'ratio of wall-clock cost per step', not 'speed-up', despite the filename
- Fixed-step probe end times: precon t_end=3.478e-5 s vs mass 3.250e-9 s (sweep_results.json) — text's 'about 3.5e-5 s' vs 'about 3.3e-9 s' (content.tex:524) correct
- fig:wsr_plat_so range: best-threshold speedups from perf_ctdev.yaml span 0.934-51.95 -> text '0.93 to 52' (content.tex:479); fig:wsr_noplat from perf_ctdev_nosurf.yaml spans 0.913-44.47 -> '0.91-44.5' (480)
- Surface-attachment examples (content.tex:480): IsoButene 3.559 -> 10.97 ('3.6 to 11.0'); MethylDeconateNHeptanePt 30.28 -> 51.95 ('30.3 to 52.0')
- Break-even bracket (content.tex:490): smallest configuration 15 total species (Hydrogen+PlatinumSmall, gas 10 + surface 5 as recorded in perf_ctdev.yaml thermo) at 0.934 < 1; next largest GRI at 64 species, 1.87-1.92 > 1
- fig:ra-speedup values (approx_ctdev.yaml, well_stirred_reactor): A2 1.074-1.284, A3 1.082-1.264, C5 1.290-2.091 -> text 'between 1.07 and 2.09' (content.tex:407); C1 0.491-0.807, below 1 in every case (408)
- fig:ra-steps-ratio invariance (content.tex:409): per-model step-ratio variation across the 4 cases <= 2.9% ('at most a few percent') while speed-up varies 16-47% ('tens of percent') — values correct; only the ratio's stated direction is wrong (FIG-04)
- fig:ra captions' case structure matches approx_figures.py: all four cases at threshold 0 ('no thresholding'), labels neglect/include third-body and fall-off; sparsity = (1 - nnz/total)*100 from the YAML numerical block
- Connector claims vs connector.yaml: step deviation vs exclude baseline <= 2.42% over all models and N ('at most 2.5%', content.tex:554); IsoOctane flow-comp clocktime x10.00 from N=1 to 6 ('a factor of ten', 556); exclude x1.18 ('less than 20%', 556); A2 flow-comp/exclude at N=10 = 2.2 ('roughly two', 557); Hydrogen negligible
- fig:connector-steps caption semantics match connector.py:306-321: baseline is the 'exclude' scenario = neglecting all cross-reactor terms; clocktime panel plots the four preconditioned ablation levels
- H2 thresholding paragraph (content.tex:628-630): unthresholded speedup 0.144 = 6.94x slower ('nearly 7 times'); best 0.934 ('0.93') at threshold 1e-10 ('the best threshold for hydrogen (1e-10)') — all confirmed from perf_ctdev.yaml
- fig:total_bw threshold coverage: every one of the 15 models has all 19 preconditioned variants (0 and 1e-1..1e-18) in perf_ctdev.yaml (300 cells) — caption's '1e-18 to 1e-1 and 0' range correct
- fig:wsr trajectory timing matches text: H2 drops sharply at ~3.4e-4 s ('reacts around 4e-4 s') and is flat to the 1.0e-3 s axis end ('steady state near 1e-3 s'); y-axis is kmol ('moles') as captioned
- fig:egr-lightoff shows 10 stages igniting sequentially (propagating front) as captioned; generated by biodiesel_egr.py:physics_figures_n10 from N10_egr{20,0}_full JSON trajectories
- Subfigure files not swapped: speed-up-pfr-well_stirred_reactor.pdf is the gas-only figure (wsr_figures.py:speedup_figure_nosurf, perf_ctdev_nosurf.yaml) under the 'without a platinum surface' caption (content.tex:500); speed-up-performance-well_stirred_reactor.pdf is the with-surface one (507)
- fig:clocktime caption matches content: mass vs preconditioned runtime vs species count with O(n)/O(n^2) guide lines, x = gas+surface species (wsr_figures.py:100-118)
- None of the 21-to-16 figure cut (PAPER_STATUS sec 6) is still referenced: dense-vs-precon bars, dual-axis dax figure, approx lin/nonlinear iteration panels, and lightoff O2 panel are all orphans only
- Paper 'well-stirred reactor' = harness problem key 'plug_flow_reactor' is physically defensible for the performance sections: model_base.py:872 builds a continuously fed, perfectly mixed IdealGasConstPressureMoleReactor (reservoir + MassFlowController + PressureController), i.e. a WSR/CSTR despite the legacy method name (perf_ctdev.py docstring: 'WSR (plug_flow_reactor)') — the remaining inconsistency is fig:wsr/sec:ra using the other, closed WSR problem (FIG-03)

### Table 1, mechanisms, bibliography

- A2 row 119 sp/841 rxn — matches a2-119-841.yaml (Cantera 4.0.0a2: 119/841) and perf_ctdev.yaml thermo (gas_species=119, gas_reactions=841)
- A3 row 119/841 — matches a3-119-841.yaml (Cantera: 119/841)
- C1 row 119/841 — matches c1-119-841.yaml (Cantera: 119/841)
- C5 row 119/843 — matches c5-119-843.yaml (Cantera: 119/843) and perf_ctdev.yaml
- Butane row 230/2461 — matches butane-230-2461.yaml (Cantera: 230/2461) and perf_ctdev.yaml
- 2-Butanone species count 315 — matches 2-butonane-ch3coch2ch3-315-1803.yaml (only the reaction count is wrong, see T1-04)
- Isobutene row 493/2716 — matches isobutene-ic4h8-493-2716.yaml (Cantera: 493/2716) and perf_ctdev.yaml
- n-Heptane row 654/4846 — matches n-heptane-c7h16-654-4846.yaml (Cantera: 654/4846) and perf_ctdev.yaml
- Isooctane row 874/6864 — matches ic8-874-6864.yaml (Cantera: 874/6864) and perf_ctdev.yaml
- Toluene row 1389/9603 — matches gasoline-surrogate-1389.yaml (Cantera: 1389/9603) and perf_ctdev.yaml
- n-Hexadecane species count 2115 — matches nhexadecane-2115-13341.yaml and the -pt- variant (only the reaction count is wrong, see T1-05)
- MD5D row 2649/10487 — matches md5d-2649-10487.yaml and md5d-pt-2649-10487-24.yaml (Cantera: 2649/10487) and perf_ctdev.yaml
- MD & n-heptane row 3787/10264 — matches md-nc7-3787-10264.yaml and md-nc7-pt-3787-10264-24.yaml (Cantera: 3787/10264) and perf_ctdev.yaml
- 2-Methyl-nonadecane row 7171/38324 — matches mmc5-7171-38324.yaml and mmc5-pt-7171-38324-24.yaml (Cantera: 7171/38324) and perf_ctdev.yaml
- Platinum row 11 sp/24 rxn — matches pt-small.yaml (11 surface species incl. PT(S), 24 reactions) and every embedded surface phase used in the campaign
- Caption claim 'reduced 5-species, 14-reaction subset' for hydrogen — ct.Interface('hydrogen-10-28.yaml','surface-small') gives exactly 5 surface species / 14 reactions; perf_ctdev.yaml records surface_species=5, surface_reactions=14 for Hydrogen-PlatinumSmall
- Caption claim 'every other pairing uses the full 11-species, 24-reaction mechanism' — verified 11/24 for all 14 non-hydrogen pairings: embedded 'surface-small' phase in the 10 mid-size gas files and 'surface-small-lc' (PlatinumSmallLC, lowercase species, same mechanism) in the 4 large ester -pt- files; all have exactly 15 gas-touching reactions; perf_ctdev.yaml records surf 11/24 for every non-Hydrogen key
- content.tex:317 '17 gas-phase models' — Table 1 has exactly 17 gas rows (lines 330-346)
- content.tex:318 '15 of these gas-phase models, excluding A3 and C1' — perf_ctdev.py MODELS list (scripts/surf-journal/perf_ctdev.py:62-77) contains exactly 15 (model, surface) pairs and excludes exactly A3 and C1 relative to Table 1
- content.tex:321 smallest configuration '15 species and 42 reactions' — correct: 10+5 species, 28+14 reactions (this is what proves the table's Hydrogen '29' wrong, not the text)
- content.tex:321 largest '7182 species and 38348 reactions' — correct: 7171+11 species, 38324+24 reactions (mmc5-pt-7171-38324-24.yaml)
- content.tex:491 'next largest, at 64' total species — correct: GRI 53 + Pt 11 = 64 (consistent with actual GRI count, inconsistent with the table's 55)
- Fuel formulas verified from species compositions in the YAML files: A2 and JetA-NOx C11H22 (POSF10325 = {C:11,H:22}), A3 C12H23 (POSF10289 = {C:12,H:23}), C1 C13H28 (POSF11498 = {C:13,H:28}), C5 C10H19 (POSF12345 = {C:10,H:19}); Toluene C7H8 = fuel C6H5CH3 (models.py:233); Butane fuel is genuinely C4H10 (models.py:132); C20H42-2 matches species c20h42-2 (models.py:386)
- Hydrogen citation smith_gri-mech_1999 correct — hydrogen-10-28.yaml header: 'Hydrogen-Oxygen submechanism extracted from GRI-Mech 3.0' (input h2o2.inp)
- GRI citation smith_gri-mech_1999 correct — file header is the GRI-Mech 3.0 CHEMKIN release text
- Butane citation zhang_shock_2013 correct — butane-230-2461.yaml header describes the Curran-group C4 base with the replaced n-butanal sub-model, i.e. the Zhang et al. 2013 n-butanal study's mechanism, and the 230/2461 size matches
- 2-Butanone citation hemken_2017 correct — file header names Hemken et al., Proc. Combust. Inst. 36 by title
- Isobutene citation li_2016 correct — NUIG 'C3' butene mechanism (header AUTHORS: C3, ver 16_03); li_2016 is Li/Zhou/Somers/Zhang/Curran PCI 36 butene paper
- n-Heptane citation mehl_kinetic_2011 correct — file header names that PCI 33 (2011) 193-200 paper verbatim
- n-Hexadecane citation westbrook_detailed_2007 correct — file header names Westbrook/Pitz/Herbinet/Curran/Silke n-octane-to-n-hexadecane mechanism (bib entry is the LLNL techreport version)
- MD5D and MD&nC7 citation herbinet_detailed_2010 correct — both file headers name Herbinet/Pitz/Westbrook biodiesel surrogate, LLNL-MI-415050
- 2-Methyl-nonadecane citation sarathy_comprehensive_2011 correct — input-files are that paper's own supplementary files (1-s2.0-S0010218011001532-mmc5/mmc9)
- Platinum citation deutschmann1996numerical correct source — pt-small.yaml is the classic Deutschmann CH4-O2-on-Pt mechanism (ptcombust.cti); entry content is right apart from the T1-09 typo
- wang2018physics is a distinct, valid bib entry (references.bib:1939, HyChem paper IV: 'bio-derived jet fuel and its blends with a conventional Jet A', Combust. Flame 198:477-489) — NOT a duplicate/typo of wang_physics-based_2018 (paper I, references.bib:586), and it is the appropriate source for the Gevo ATJ C1 row
- A2/A3/C5 citation pair wang_physics-based_2018 + xu_physics-based_2018 — both keys exist (references.bib:586, 743) and are HyChem papers I and II, the standard citation set for the HyChem highT models
- Non-mechanism keys in audited span all exist in references.bib: cantera (line 11), testing_package (line 799), walker2022generalized (line 832)
- surf-chem-paper.log contains no undefined-citation or undefined-reference warnings; surf-chem-paper.blg has only 2 warnings (empty pages in liang_towards_2009 — outside this span — and the deutschmann1996numerical volume/number conflict, see T1-09)
- PAPER_STATUS.md's 'Table 1 missing an A1 row' item is genuinely resolved — 'A1' no longer appears anywhere in content.tex
- Everything traces to ct-dev: all counts above were recomputed with Cantera 4.0.0a2 against the current files in cantera_adaptive_testing/models/ and cross-checked against perf_ctdev.yaml (the ct-dev campaign aggregate PAPER_STATUS names as Table 1's grounding); no Feb-2025 fork-era file was used

### Mathematics, internal consistency, editorial

- Eq. dci_dnj algebra verified correct: d[n_i]/dn_j = P(N delta_ij - n_i)/(N^2 RT) = (N delta_ij - n_i)/(VN) via PV=NRT (content.tex:141)
- Re-check item 9 PASSES: lines 157-160 both carry delta_ij, with delta_ij/V on i in [1,G] (gas) and delta_ij/A on i in [G+1,l] (surface), matching the prose order 'constant volume gas-phase ... and the surface-phase ... respectively' at line 156 - the author's recent range/delta fix landed correctly (matches PAPER_STATUS sec 7 description)
- Concentration definitions n_i/V (gas, [1,G]) and n_i/A (surface, [G+1,l]) correctly assigned at content.tex:153-154 (species-counting range convention is deliberate per author)
- dV/dn_j = RT/P = V/N for constant-pressure ideal gas, so the (V/N)omega-dot_m coefficient in Eq. gas_contrib (content.tex:221) is algebraically consistent with dV/dn_j * omega-dot_m at line 215 for gas-phase j
- Preconditioner definition P = I - gamma*J with gamma = dt*beta (content.tex:264-271) matches the standard CVODES BDF Newton-matrix convention
- Thresholding case structure is logically exhaustive and mutually exclusive (case 2 is the exact negation of case 1) once the missing absolute value is inserted (content.tex:273-279)
- Paper's off-diagonal-only pruning condition (i != j) matches the implementation: cantera/src/numerics/AdaptivePreconditioner.cpp:61 tests it.row() != it.col()
- All \ref/\eqref targets resolve: 0 dangling references across content.tex + surf-chem-paper.tex (9 labels are unused, which is harmless)
- All 56 distinct \cite keys in content.tex + wrapper exist in references.bib (0 missing; full bib audit is another agent's pass)
- Companion document exists as claimed by the appendix: network-derivation.tex (31,864 bytes) with compiled PDF, walker-thesis/surf-chem-paper/
- Abstract numbers internally consistent with body: 15-7182 total species (content.tex:321), up to 52x single-reactor speed-up (line 480), 'nearly 500' per-step ratio = 491.8 at N=10 (line 522), up-to-ten-reactor network (line 287), direct-solver-cannot-finish claim (lines 533-537)
- Conclusions' '52 times' and 'nearly 500 times' (content.tex:671) match body values 52.0 (line 480/481) and 491.8 (line 522)
- Largest-configuration arithmetic checks: 7171+11 = 7182 species and 38324+24 = 38348 reactions (content.tex:321 vs Table 1 rows 346, 348)
- Reaction-composition percentages consistent between lines 371 and 459 (about 91% elementary, 2% third-body, 7% fall-off)
- Steps-ratio direction in conclusion (content.tex:673) is consistent with the precon/direct definition at line 380 - only the 'times fewer' phrasing flagged, not the direction
- Parametric-study figure/label/file correspondence correct: fig:param_phi = Phicontour_0.9 (fixed phi, varying T), fig:param_T = Tcontour_1350 (fixed T, varying phi), and the 'respectively' ordering at line 636 matches
- No doubled-word typos and no \revised{}/\former{} leftovers anywhere in content.tex (regex sweep)
- siunitx usage otherwise consistent: \SI{4e-4}{\second}, \SI{22.6}{\hour}, \SI{112.6}{\milli\second}, \SI{143}{\second}, \num/\numrange forms all well-formed except the two unit-less captions flagged in ED-SPELLING-BATCH
- Verified code fact 1 for the thresholding assessment: prunePreconditioner zeroes values in place via it.valueRef()=0 and never removes entries from the sparsity structure (AdaptivePreconditioner.cpp:56-66; makeCompressed() at line 46 retains explicit zeros)
- Verified code fact 2: initialize() guard bug - both branches test m_drop_tol == 0 (AdaptivePreconditioner.cpp:30-35), so the ILUT fill factor is never set and stays at Eigen's default 10 (IncompleteLUT.h:120); fill budget is sized from stored nonzeros as fill_in = (amat.nonZeros()*m_fillfactor)/n + 1 (IncompleteLUT.h:270)

---

*Generated 2026-08-10 by a 14-agent audit workflow (7 finders + 7 adversarial verifiers). Raw agent output:*
*session task `wvzjgamf6`, workflow `wf_94f813d3-9b2`.*
