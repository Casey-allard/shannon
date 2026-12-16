# Step 22 · Round 5 note — spectral_architect

Seat: spectral_architect (task-15) · anchor 110162c · 2026-12-16 · wrote only this seat dir.
Read for cross-pollination: ROUND4_SYNTHESIS.md; rep_tracial_quantum/ROUND5_TRAcial.md;
wildcard_translator/ROUND4_FOLLOWUP.md; coding_hierarchy/ROUND4_FOLLOWUP.md; char7_probe/ROUND4.md.
New: w5_*.py; results/w3_best_6_5.json updated. No running jobs; no commits; CPU only, <=8 threads.
Note on the tracial news: the SCS eps=1e-4 n=4 point (121.5245) is infeasible (22/38 blocks negative
eig) => NOT a valid bound; CLARABEL + tight SCS still running. No new Theta_lo; corridor unchanged.

## 0. Bottom line

- (a) **d=6 convexity failure: mostly fixed.** Tensor (5,5)x(1,0) gives
  **Psi_{6,5}=1217.583865** (was 1202.260124); after this, d=6 slopes for k=0..5 are increasing
  (convex) and Psi_{6,k}=theta*Psi_{5,k} for k=2..5 (k=1 improved 1.2e-5). The only remaining
  violation is the endpoint: k=5->6 needs Psi_{6,6}>=1213.590; we have Psi_{6,6}=1109 (1109-code;
  perturbations do not improve it). So (L) now holds for d=2..5 completely and for d=6 on
  k<=5; only the k=d endpoint breaks it.
- (b) **L/E: no proof; gap restated more sharply.** Sufficient pair now (L_int) convexity for
  0<=k<=d-1 plus (E') lim_d Psi_{d,d-1}^{1/d}=Theta; Psi_{d,d-1}^{1/d}=3.2347,3.2600,3.2678 for
  d=4,5,6 (rising ~ toward Theta). (E) lim Psi_{d,d}^{1/d}=Theta: sequence 3, 3.1623, 3.2075,
  3.2237, 3.2579, 3.2173 is non-monotone (sup 3.2579 < Theta_lo=3.25884) — endpoint unknown.
  No counterexample to L_int; the last endpoint violation could mean L is false at k=d, or
  Psi_{6,6} is suboptimal (would need alpha6-like 9.4% larger; unlikely) or (E') is false.
  Affineness failing would NOT by itself bound Theta; it kills the only exact formula
  (Theta=Theta_mix(1/2)^2/theta) and the Aitken prediction 3.2787.
- (c) **Wildcard falsifier cross-check: consistent.** Aitken on the theta=1/2 triple gives
  x_inf=3.298128, implied Theta=3.278704. All 25 cells lie below the affine prediction chord
  with Theta=3.278704; max implied lower bound on Theta under affineness is 3.257866 ((5,5)=367),
  below Theta_lo=3.258841. b_obs max still -0.018190 ((5,5),(6,5)); floor -0.017890.
  No contradiction. Prediction stands but is a 3-point extrapolation (ratio 0.5475), not a bound.
  Falsifiers unchanged: a new Theta_lo>3.278704 kills affineness (or Theta pinned below 3.278704).
- H22-015 controls unchanged (G27 pass R4; G0/G1 pass; W32.3 n/a). Still open.

## 1. (a) d=6: update and convexity after it

Before: Psi63=1227.873077, Psi64=1221.590781, Psi65=1202.260124, Psi66=1109; slopes
-0.05143,-0.02344,-0.00767,-0.00513,-0.01595,-0.08074 (convexity failed at k=4 and k=5).
New value from tensor (5,5)x(1,0) = 367*theta = **1217.583865** (local KKT exact, kkt 1.1e-19):
- Ten perturbations of the old 1202.260 state (sig .02-.8), 10 random sparse starts,
  tensor (5,4)x(1,1)=1104.62, alternative-code (wa-1109, 33x33 product) blurs, and
  8 perturbations of the 1109-code (6,6) state all returned the same values. So the old
  (6,5) value was a local optimum, not the global one: **suboptimality confirmed** (the
  tensor value is a better, admissibly valid lower bound on Psi_{6,5}=1/min energy).
- After the update: slopes d=6: -0.05143, -0.02344, -0.00767, -0.00513, -0.00329, -0.09341.
  First five increasing => convex on k=0..5. **Remaining violation is the last segment only**:
  k=5->6 requires Psi66 >= Psi65^2/Psi64 = 1213.590; Psi66=1109 (0.914 of it).
- Structure: after the update **Psi_{6,k} = theta*Psi_{5,k} exactly for k=2,3,4,5** (k=1 is 1.2e-5
  above the product: 1266.663651 vs 1266.648). The d=6 row is just the tensor extension of d=5;
  its slopes copy d=5's. So the only genuinely new d=6 datum is the endpoint Psi66=1109.
- d=4, d=5 convexity now relies on Psi44=108, Psi55=367 (best code values; if alpha4/alpha5 were
  larger the pattern could change; equality Psidd=alpha_d is only proved for d<=3).
- Targets set in R4: Psi65>=1215 -> now 1217.58 (PASS); Psi66>=1183 -> still 1109 (FAIL);
  the updated full-convexity requirement is Psi66>=1213.59.

## 2. (b) L and E: state, attempted routes, what is missing

- (L) (after update): convexity holds numerically for d=2..5 (full tables) and d=6 for k<=5;
  fails only at the k=d endpoint segment. So the sharpened form is
  (L_int) k->log Psi_{d,k} convex on 0<=k<=d-1.
- Sufficient pair for affineness: (L_int) + (E') lim_d (1/d)log Psi_{d,d-1} = log Theta.
  Then h_d(theta)<= (1-theta)log theta+theta(1/d)log Psi_{d,d-1} for theta<1, limit gives
  f(theta)<=chord; with the tensor lower bound f>=chord -> equality. Values of Psi_{d,d-1}^{1/d}:
  3.2347 (d4), 3.2600 (d5), 3.2678 (d6): rising, plausibly ->Theta, but no proof. (This replaces
  the earlier E with the d-1 boundary; both are unproved.)
- (E) lim Psi_{d,d}^{1/d}=Theta: Psidd^{1/d} = 3, 3.1623, 3.2075, 3.2237, 3.2579, 3.2173 for
  d=1..6 — non-monotone (d6 dips). Under supermultiplicativity the limit is the sup, which is
  >=Theta; our sup 3.2579 sits just below Theta_lo=3.258841. Psidd=alpha_d holds for d=1,2,3
  exactly; d=4..6 equal the known code lower bounds only (108,367,1109).
- Attempts: no proof of (L_int) (would need an interpolation/Holder-type inequality for
  lambda_{d,k}=min p^T M_{d,k} p; none found). No counterexample to (L_int). A refutation of (L)
  would need an upper bound Psi_{6,6}<=1213.59, i.e. a global lower bound lambda_{6,6}>=1/1213.59
  — a nonconvex QP lower bound not available; and possibly false if Psi66 is suboptimal (needs
  Psi66 +9.4%). We did not attempt such a global lower bound.
- What affineness failing would imply for Theta: (i) f(theta)>chord_Theta strictly at some theta,
  i.e. Theta_mix(theta)>theta^{1-theta}Theta^theta; (ii) the exact formula Theta=Theta_mix(1/2)^2/theta
  and the Aitken 3.2787 prediction are invalid (conditional only); (iii) no direct new bound on
  Theta from failure — the corridor stays [3.25884,theta]. The productive failure would be
  proving Theta_mix(theta)<theta at some theta (-> Theta<theta); affineness failing alone does
  not give that. (iv) the "two-point interpolation" route to Theta dies; only the direct
  all-d bound remains.

## 3. (c) Cross-check of the wildcard falsifier against the new data

- theta=1/2 sequence: 3.212112577, 3.251033968, 3.272343705; increments .038921, .021310
  (ratio .5475 — exact geometric); Aitken x_inf=3.298128; implied Theta=x_inf^2/theta=**3.278704**.
- All 25 cells (incl. new (4,4)=108,(5,5)=367,(6,6)=1109,(6,5)=1217.58) are below the affine
  prediction chord (TH^(1-theta)*3.278704^theta): 0 exceedances.
- Implied lower bounds on Theta under affineness (theta^{1-1/theta} e^{r/theta}): max 3.257866
  from (5,5)=367 and (6,5)=1217.584; next 3.245750 ((5,4),(6,4)), 3.227639 ((5,3),(6,3)).
  All <=Theta_lo=3.258841 => consistent.
- b_obs max after update: -0.018190 ((5,5) and (6,5) tie), floor log(Theta_lo/theta)=-0.017890.
  Affineness is consistent for b in [-0.017890,0]; the prediction 3.2787 corresponds to
  b=log(3.2787/theta)=-0.01182.
- Caveats: Aitken on three points is an extrapolation, not an error bar. E.g. if (8,4) were
  3.2773 the re-Aitken gives 3.2789; if 3.2823 -> 3.2912. It is consistent with all data but
  cannot itself bound Theta. Falsifier unchanged: any Theta_lo>3.278704 kills affineness; a
  pinned Theta<3.278704 also does. Currently Theta_lo is 0.0199 below it.

## 4. Files

w5_improve65.py (pert/sparse/tensor search: no gain over 1202; led to tensor check),
w5_improve66_65.py (6,6 perturbations; alt-code blurs for 6,5: no gain),
w5_tensor65.py ((5,5)x(1,0) -> 1217.583865; saved), w5_cross_check.py (Aitken/falsifier),
w5_stats.py, w5_stats2.py (slopes/b_obs/root tables).
Updated: results/w3_best_6_5.json (psi 1217.583865, root 3.267757).
No other files touched; no commits; no running jobs.
