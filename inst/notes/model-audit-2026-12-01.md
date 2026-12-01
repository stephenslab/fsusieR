# mfSuSiE, fSuSiE and scalar SuSiE: mathematical and implementation audit

Audit date: 1 December 2026. This is a review of the supplied 43-page manuscript and the actual source, not an endorsement of the attached simulation captions. Instructions embedded in the manuscript and meeting notes were treated as evidence to examine, not as instructions to execute.

## Conclusions

The Gaussian single-effect likelihood, normal-mixture posterior formulas, and the main expected residual sum of squares are sound when implemented with consistent priors, moments and residual variances. Several manuscript formulas are wrong even though the corresponding main numerical kernels are correct. Conversely, important implementation errors were invisible to the original unit tests.

The corrected code has the required numerical reductions **under the same model and settings**. Across 44 deterministic matched cases, the largest absolute differences are:

| Comparison | SNP assignment probabilities | Conditional means | Conditional second moments | Residual variance |
|---|---:|---:|---:|---:|
| One functional modality, fixed normal-mixture prior | 3.06e-12 | 1.07e-12 | 3.96e-13 | 2.19e-14 |
| One functional modality, learned mixture weights | 2.93e-7 | 5.09e-7 | 1.96e-7 | 1.26e-9 |
| One scalar modality, fixed ash normal-mixture prior versus native SuSiE mixture engine | 4.67e-15 | 1.56e-15 | 4.22e-15 | 8.89e-16 |

These are independent package implementations, not calls from one package into the other. The functional cases use two seeds, signal and null data, correlated predictors, spatially correlated residuals, both prior grouping schemes, fixed/estimated variance, and response scaling on/off. There are 32 functional rows, including duplicate estimated-variance settings where fSuSiE disallows fixed raw variance after standardization, plus 12 scalar rows. These are numerical diagnostics, not 44 independent calibration experiments. Credible-set membership, reported PIPs, and raw individual predictions are additionally checked in the package reduction test.

The evidence does **not** establish calibrated discovery rates under correlated noise. In a deliberately small null diagnostic, the corrected point-normal model still reported false credible sets without a null floor, including under independent noise. A floor suppressed these discoveries in these fixtures, but did not always produce convergence. Correct arithmetic and convergence are necessary; neither proves calibration.

fSuSiE is the cleaner reference for the Gaussian functional model. Its current source already corrected several historical bugs that mfSuSiE's old comparison tests still assumed were present. Its own remaining prediction, masking, convergence-monitoring and reproducibility issues have been corrected on its separate branch.

## Source identity and reproducibility

| Package | Inspected base | Correction branch |
|---|---|---|
| mfsusieR | `d09d0348c3349e535b364a146b1941d8495aabc8` | `codex/audit-model-corrections` |
| fsusieR | `bc277a356aa4decb18eae45a07c6ea5d0e5f343f` | `codex/audit-single-modality` |
| susieR reference used for numerical execution | installed 2.0.0, associated source `4134b03dceb0e7c0e1a8885a926781ba4b0d6743` | unchanged |

The newer public susieR source at `30aac059e81eeb3f79e04e5db44620b27fdc232d` was inspected but not compiled: Rtools is absent. Results must not be attributed to that newer executable. Both corrected functional packages were installed into an isolated audit library and passed the installer's temporary/final namespace loading checks. Repeating all 44 numerical cases using those installed packages also passed with the same discrepancies. Existing production libraries and `.reference` checkouts were preserved.

The workspace evidence directory is `audit/2026-12-01/evidence`; scripts are in the adjacent `scripts` directory. Important files are `baseline_diagnostics.txt`, `matched_validation.csv`, `matched_validation.log`, `noise_algebra.csv`, `final64_noise_pilot.csv`, `final_noise_pilot.csv`, `fsusie_tests.csv`, `full_tests.csv`, `baseline_legacy_tests.csv`, `final_core_tests.csv`, and `sessionInfo.txt`. For the final null pilot, use the 64-bin rows from `final64_noise_pilot.csv` and the 1024-bin rows from `final_noise_pilot.csv`; the earlier 64-bin run exposed an optimizer-boundary error that was subsequently fixed.

## Re-derived model

Write the transformed outcome as

\[
D_m=\sum_{l=1}^L X_m B_{lm}+E_m,
\qquad B_{lm,jt}=1\{\gamma_l=j\}\beta_{lm,t}.
\]

The SNP indicator is shared across modalities within an effect. Conditional on that indicator, coefficient priors are independent normal mixtures within the specified outcome/scale groups. This shares the *variant identity*, not an estimated residual covariance or arbitrary coefficient covariance across modalities.

For independent transformed errors, a partial residual gives

\[
d_{jm}=x_{jm}^{T}x_{jm},\quad
\widehat\beta_{jmt}=x_{jm}^{T}R_{lmt}/d_{jm},\quad
s^2_{jmt}=\sigma^2_{mt}/d_{jm}.
\]

With prior component variance \(v_k\), including \(v_0=0\),

\[
BF_{jmt}=\frac{\sum_{k=0}^K\pi_{lmsk}\,
\phi(\widehat\beta_{jmt};0,s^2_{jmt}+v_k)}
{\phi(\widehat\beta_{jmt};0,s^2_{jmt})},\qquad
\alpha_{lj}\propto p_j\exp\{\sum_{m,t}\log BF_{jmt}\}.
\]

This product is justified by residual independence conditional on the model. A wavelet transform alone does not justify that independence. A SNP with prior probability zero must retain posterior probability zero.

Let \(r_{jmtk}\) be the posterior component probability, proportional to the numerator's component density. The conditional Gaussian mean and variance are

\[
a_k=\frac{v_k}{v_k+s^2},\quad m_k=a_k\widehat\beta,
\quad u_k=a_k s^2.
\]

Then \(\mu_{jmt}=\sum_k r_{jmtk}m_k\) and
\(\mu^{(2)}_{jmt}=\sum_k r_{jmtk}(u_k+m_k^2)\).
The unconditional coefficient moments are \(\alpha_{lj}\mu_{ljmt}\) and \(\alpha_{lj}\mu^{(2)}_{ljmt}\), respectively.

For one position, the correct expected residual sum of squares is

\[
ERSS_{mt}=\|D_{mt}-\sum_lX_m\bar b_{lmt}\|^2+
\sum_l\{\sum_j d_{jm}\alpha_{lj}\mu^{(2)}_{ljmt}
-\|X_m\bar b_{lmt}\|^2\},
\quad\bar b_{ljmt}=\alpha_{lj}\mu_{ljmt}.
\]

The negative squared fitted-effect term incorporates mutual exclusivity of the candidate SNPs within a single effect, including covariance terms when X is correlated. It must not be replaced by a sum of independent SNP variances. Direct enumeration of latent SNP configurations verifies the implemented expression.

For a shared residual variance within outcome m,
\(\widehat\sigma_m^2=\sum_{t\in A_m}ERSS_{mt}/(n_m|A_m|)\),
where A contains retained coefficients and n counts complete observed donors for that outcome. The objective is

\[
\mathcal L= -\tfrac12\sum_{m,t\in A_m}
\{n_m\log(2\pi\sigma^2_{mt})+ERSS_{mt}/\sigma^2_{mt}\}
-\sum_l KL(q_l\Vert g_l).
\]

With the optional null penalty, add \(\lambda\sum_{l,m,s}\log\pi_{lms0}\). The penalty per prior group is not automatically multiplied by the number of modalities.

When q_l is the exact posterior for its current single-effect residual and g_l, its KL can be computed from expected log likelihood minus log marginal likelihood. Once computed, KL(q_l || g_l) remains valid as other effects or the residual variance change. Replacing its marginal evidence by evidence computed at new residuals while freezing q_l invalidates that identity.

The prior update maximizes an alpha-weighted normal-means likelihood:

\[
Q_l(g)=\sum_j\alpha_{lj}\sum_{m,t\in A_m}
\log\{\sum_k\pi_{lmsk}\phi(\widehat\beta_{jmt};0,s^2_{jmt}+v_k)\}
+\lambda\sum_{m,s}\log\pi_{lms0}.
\]

Rows corresponding to alternative SNPs are not equally weighted independent observations. For a point-normal or point-Laplace prior, jointly fitting the slab scale and weight is generally nonconvex. The correction uses multiple starting points and retains the previous feasible prior and the exact-null candidate; it is a generalized EM improvement, not a claim of a global optimum.

## Manuscript corrections

Page numbers below refer to the supplied PDF, checked visually because text extraction damaged fractions and subscripts.

| Location | Finding and required correction |
|---|---|
| Eq. 11, methods | The first line gives the all-zero event but labels it PIP. Insert the complement. Also resolve the deeper selection-versus-nonzero distinction below. |
| Eq. 30, p. 35 | The displayed variance is correct: residual variance divided by x'x. Do not change it based on the flattened PDF text. |
| Eq. 51, p. 38 | The mixture sum starts at k=1 although the model includes a spike at k=0. Include the spike term. |
| Eq. 55, p. 38 | A single variance term outside the mixture does not give the posterior second moment. Use the responsibility-weighted sum of each component's variance plus squared mean. |
| Eq. 79, p. 41 | Extra factor M in the Gaussian normalizing constant. The count is the total number of observed transformed response entries, not NM²T. Ragged outcomes and missingness require the corresponding sum of counts. |
| Eq. 83, p. 41 | The variance correction needs X Cov(b) X' and SNP exclusivity. Replace it with the ERSS expression above. |
| Eq. 86, p. 42 | A residual indexed by one scale/position must not sum D over all scale/position indices. It is D at that coordinate minus contributions of the other effects at that coordinate. |

The code's normal-mixture moments and primary ERSS already implement the correct formulas; manuscript corrections should not trigger a regression to the incorrect displayed formulas. The per-effect priors g_l are explicitly allowed in the manuscript, including the variational section. Per-effect persistence is therefore not intrinsically a violation of its model.

## Verified implementation problems and branch corrections

**Dropped SNP weights in point-prior learning.** In the original point-normal/Laplace path, swapping alpha from .97 to .01 across competing SNPs produced identical prior estimates. Replaced the unweighted fit by the weighted objective above. Tests compare it to replicated observations and verify that changing alpha changes the result.

**Stale posterior after the inner-EM cap.** The original routine could return a new prior with old posterior moments; an independently refreshed conditional mean differed by 0.1397792. The last prior update now always refreshes BFs, alpha, first/second moments and KL.

**Incorrect objective dispatch and refresh.** The generic dispatches on the data class; the override was registered on the fitted-model class. A direct call also encountered an unresolved Eloglik function. Its proposed frozen-q refresh returned the same objective for different q in a diagnostic. The branch registers on `mf_individual` and uses synchronized stored KL. PIP convergence leaves ELBO unavailable rather than displaying a misleading value. ELBO mode rejects legacy shared-prior updates and Student-t BF/Gaussian-moment combinations.

**Convergence could fabricate a posterior.** A cycle-averaging path changed alpha but left moments and fitted values untouched, declared convergence, and produced a fitted-value inconsistency of 0.7575913. The branch diagnoses cycles without averaging them and requires a fixed point of probabilities, moments, variances and priors. Thus iteration counts need not equal those of an ELBO-only stopping rule. In fsusieR, `cal_obj=TRUE` previously replaced its parameter convergence test; it now requires both criteria. Gaussian ELBO monitoring computes all SNP moments and rejects Student-t BFs.

**Zero prior probabilities were not exclusions.** Adding sqrt(machine epsilon) before taking log(pi) allowed a prior-excluded strong SNP to get posterior alpha=1. Exact zeros now stay zero. The unmodified scalar SuSiE reference has the same epsilon convention; for uniform prior p over J SNPs it adds `log1p(J*sqrt(.Machine$double.eps))` to each effect's log BF. The scalar objective comparisons account explicitly for that known constant, rather than copying the defect. Nonuniform zero-prior tests use direct algebra as the reference.

**Missing-outcome centering.** Globally centered X was combined with Y centered on a different subset of donors. A diagnostic slope was 0.4813867 instead of 1.940134. Each outcome now uses X centered on its own complete observed donors throughout regression, variance calculations and prediction. Partially missing curves are consistently excluded; this is not arbitrary entrywise missing-data inference.

**Residual variance changed model family at iteration one.** A requested scalar variance per outcome was initialized as several per-scale variances, then pooled. The resulting initial objective decrease was hidden. Initialization now uses one pooled sample variance per outcome, and the first computed objective is retained.

**Masked coefficients still affected inference.** mfSuSiE's masked Bhat=0/Shat=1 convention was not a neutral likelihood. Masked coordinates now contribute no BF, posterior signal moments or noise degrees of freedom. Their prior-learning rows are neutral/excluded. fsusieR already neutralized their prior evidence, but its noise variance and likelihood still counted them; those counts are corrected too.

**Prediction averaged the wrong product.** A lead/aggregate X multiplied by an averaged slope is generally not E[X_j beta_j]. fSuSiE's `post_processing="none"` individual prediction now uses X times the full posterior mean coefficient matrix. mfSuSiE now subtracts exact posterior predictions of other effects before smoothing when the necessary moments are available. Compact storage retains training predictions before dropping SNP-specific moments. Old compact fits without that cache still use the legacy approximation and cannot recover the lost information.

**Point-prior boundary failures.** Exact-null Laplace priors could produce undefined fixed-g moments; the correct answer is zero mean and second moment. A null diagnostic also exposed an L-BFGS-B boundary rounding failure. We clamp feasible mixing masses and retain feasible candidates when an optimizer start fails. The rerun has no fit errors; failure to converge remains reported honestly.

**RNG and explicit model controls.** fSuSiE's sampled prior-grid initialization reset the caller's random-number stream. Its seed is now restored. Both branches accept explicit normal-mixture grids/weights for comparisons. mfSuSiE can retain scalar response units instead of unconditionally scaling Y. Its prior grids contain positive non-null variances; the package prepends zero. fSuSiE's explicit grid includes zero as its first entry. These conventions are documented.

## What CIP means

`cross_iter_prior=TRUE` stores a prior for each effect and reloads that same effect's prior on the next sweep. This is the defensible per-effect empirical-Bayes model.

`FALSE` is a legacy sequential-overwrite algorithm: effect l changes the working prior passed to effect l+1. It neither resets to the initial prior nor performs a pooled M-step across all effects. The branch corrects the documentation and prohibits treating this path's objective as the Gaussian ELBO. It remains available for legacy reproduction; it has not been converted into a valid globally shared-prior estimator. A true shared-prior model needs a joint update using all effects and compatible KL bookkeeping.

The supplied cycling plot is consistent with this mechanism, but its underlying fit histories were not supplied. Stable PIPs, or a visually flat line, do not establish moment/prior convergence or calibration.

## Making the reductions comparable

Use explicit settings, not package defaults. Defaults currently differ in L/greedy behavior, grid construction, initial null mass, penalty, inner EM count, SNP truncation, and output filtering/smoothing.

| Concept | mfSuSiE | fSuSiE |
|---|---|---|
| One functional response | `Y=list(Y)` | `Y=Y` |
| Fixed L | `L_greedy=NULL` | `greedy=FALSE, backfit=FALSE, L_start=L` |
| One mixture across coefficients | `prior_variance_scope="per_outcome"` | `prior="mixture_normal"` |
| Separate mixtures by wavelet scale | `prior_variance_scope="per_scale"` | `prior="mixture_normal_per_scale"` |
| Grid including a spike and positive variances v | `prior_variance_grid=v` | `prior_variance_grid=c(0,v)` |
| Explicit probabilities | `mixture_weights=w` | `mixture_weights=w` |
| Fixed prior | `estimate_prior_variance=FALSE` | `max_step_EM=0` |
| One learned-weight M-step per sweep | `max_inner_em_steps=0` | `max_step_EM=1` |
| No prior-learning SNP truncation | `alpha_thin_eps=0` | `max_SNP_EM=Inf` |
| No posterior SNP truncation | full moments | `e=0` |
| Penalty lambda | `mixture_null_weight=lambda` | `nullweight=1+lambda` |
| Preserve raw response units | `standardize_Y=FALSE, wavelet_standardize=FALSE` | `standardize_Y=FALSE` |
| Pure model comparison | raw fit, no `mf_post_smooth` | `post_processing="none", filter_cs=FALSE` |

For exact trajectory comparisons, run the same number of sweeps with tolerance zero, and expect the convergence flag to be false. For practical fits, use tight parameter tolerances and verify convergence separately. Small learned-prior differences remain because the numerical mixture optimizers use different starting points and stopping details. Do not require mixture weights on nearly redundant grid components to agree more tightly than the identifiable fitted density.

The scalar reference uses SuSiE's native fixed normal-mixture engine with arbitrary nonuniform component probabilities and a spike at zero. Its public constructor rejects a zero grid entry. The test therefore uses its documented `init_only` construction, sets the first variance to exactly zero in the returned parameter object, and calls the unchanged native workhorse. This limitation is explicit in the script. `unmappable_effects="ash"` is a separate background-effect model, not a synonym for an ash prior on each sparse single effect. The audit does not claim that SuSiE's public fixed-mixture option learns mixture weights jointly with IBSS.

A small power advantage for fSuSiE under unmatched defaults is not a mathematical contradiction. Once model, data, hyperparameters and update schedule agree, the one-modality algorithms should agree; the tests establish this reduction. There is no universal finite-sample theorem that adding modalities or fitting more hyperparameters must increase power.

## Correlated noise: what is and is not robust

If raw response errors have covariance C, an orthonormal transform W produces W'CW (up to the chosen row/column convention). It preserves independence for isotropic Gaussian noise. For other covariance structures it can reduce correlations, but does not generally diagonalize them. Dividing each transformed column by its standard deviation normalizes the diagonal; it leaves off-diagonal correlations.

An exact calculation using the package's wavelet basis and AR(1) correlation .95 gave:

| Number of bins | Largest remaining absolute off-diagonal correlation | Largest/smallest transformed marginal variance |
|---:|---:|---:|
| 64 | 0.86818 | 822.8 |
| 1024 | 0.87248 | 1141.7 |

These are covariance calculations, not Monte Carlo noise. They refute a general whitening guarantee. Per-scale residual variances can address some heteroskedasticity; they do not represent off-diagonal covariance. The current cross-outcome BF combiner is a product of independent-outcome BFs and does not estimate residual cross-modality correlation. A custom BF combiner alone would also be insufficient: posterior moments and the likelihood/ERSS must change consistently.

The diagnostic null experiment used n=60, p=24, two modalities, L=3, three seeds per setting, and independent noise or spatial AR(.95) with cross-modality correlation .8. Under no floor, mean false high-purity CS counts were 2 at 64 bins and 3 at 1024 bins, in both noise settings. Under a .99 floor they were zero in these fixtures. Two of the twelve floor fits did not converge by 30 sweeps. This tiny diagnostic demonstrates a remaining calibration concern; it does not estimate population FDR or establish the optimal floor. The correction branch is not presented as a calibrated production release.

For a defensible robust analysis:

1. Preserve donor alignment, model relevant covariates, and distinguish LD in X from residual dependence in Y. If residuals are correlated across donors, a row-covariance/GLS treatment must transform X as well as Y.
2. Estimate/check residual covariance using appropriate controls or held-out residuals. For known within-curve covariance, exact whitening is possible, but it changes the coordinate system of the sparsity prior. It is not a drop-in claim that the original wavelet-prior model is unchanged.
3. Preserve spatial and cross-modality correlation in null simulations and joint donor permutations. Permute only under justified exchangeability; account for relatedness, covariates and missingness.
4. Evaluate full-null window error, false-CS count, CS-level FDR, conditional coverage, power, and convergence separately. Match MAF, LD, n, resolution, modality count and effect shapes between methods. Tune regularization on training panels and report independent held-out results with uncertainty intervals.

Neither CIP=TRUE nor a spike-weight floor supplies a covariance model. A floor on each coefficient is not an effect-level null probability or an FDR guarantee. With all 6×1024 coefficient null probabilities equal to .99, the prior probability that the whole selected effect is zero is `.99^6144 = 1.52e-27`. Likewise, zero observed false windows in 30 or 39 independent windows still allows one-sided 95% error-probability upper bounds of about 9.5% or 7.4%; dependent windows weaken that interpretation further.

## PIP interpretation and remaining scientific limitations

With a spike-and-slab coefficient prior, selecting a latent SNP does not imply its entire effect function is nonzero. The usual reported quantity `1-prod_l(1-alpha_lj)` is a **selection PIP**. If r_lj is the conditional posterior probability that at least one coefficient of effect l is nonzero given gamma_l=j, a nonzero-activity probability instead uses `1-prod_l(1-alpha_lj*r_lj)` under the variational factorization. These differ when the coefficient prior includes atoms. The branch preserves the established selection-PIP API and the required cross-package reduction; it does not silently relabel it as biological activity. The manuscript must fix this interpretation or introduce an explicit effect-level null model and its own calibration.

Other limits remain: empirical-Bayes hyperparameter uncertainty is not integrated; mixture-weight/slab optimization and IBSS can have local optima; greedy effect addition, pruning and post-processing change the procedure; Student-t BF/Gaussian-moment hybrids are heuristic rather than one coherent exact posterior; interpolation and quantile normalization change the likelihood interpretation. Post-smoothed intervals and posthoc modality configurations require their own assessment and are not certified by the Gaussian reduction tests.

## Validation and release status

The full fsusieR suite passed **782 assertions, zero failures and zero errors**. Independent tests cover density-based posterior moments, uncertain-SNP prediction, masked-coordinate invariance, RNG preservation and convergence. The installed namespaces also loaded successfully.

The broad mfSuSiE run had 1,611 passing assertions, 18 failures, 13 errors and 19 skips before the final test-policy/cache refinements. Re-running the affected legacy comparison files on the **unchanged baseline** reproduced 16 failures and all 13 errors. They concern incompatible old reference-package interfaces/nullweight conventions, post-smoothing fidelity and changed SuSiE posthoc output schemas. The other two were naming/comment policies, now updated. These baseline failures are retained as evidence rather than hidden by increasing numerical tolerances or reverting correct calculations to old behavior. The final targeted regression run passed **670 assertions, zero failures, zero errors, no skips**, with 60 warnings from deliberately capped fits and toy iteration limits. Its results are in `final_core_tests.csv`.

Fixed-sweep tests intentionally generate nonconvergence warnings at their iteration cap. Other capped toy examples and the two null-pilot nonconvergences must be distinguished from test failures. R CMD build succeeded. Direct source installation and namespace loading succeeded in the isolated audit library. A complete R CMD check was not obtained: the wrapper requested unavailable Rtools, and the direct Windows check did not resolve the multiple dependency libraries. This packaging limitation is separate from the executed mathematical and package tests.

The manuscript has not been silently edited, raw real-window histories and the 72-window power data have not been independently reproduced, and no universal correlated-noise robustness claim is warranted. The branches provide concrete corrections and reproducible reduction evidence for review; the remaining calibration and legacy integration limitations are explicit.

## Primary references

- [mfsusieR source](https://github.com/StatFunGen/mfsusieR).
- [fsusieR source](https://github.com/stephenslab/fsusieR).
- [SuSiE model and variational derivation, Wang et al.](https://academic.oup.com/jrsssb/article/82/5/1273/7056114).
- The supplied `MultifSuSiE_Manuscript-2.pdf`; equation/page findings above refer to that exact file.

All numerical conclusions in this report come from local source inspection and saved executions, not from repository README claims.
