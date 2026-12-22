# c7-e-w3 — Phase 100: rigorous H_W certificates, thresholds, scope fixes, validator

**Role:** independently verify the low-weight spanning-basis/cocircuit H-bound method,
compute exact D_B/Z/weights for B∈{n21,n24new,n30new}, establish rigorous
`P_B(a·Y≠0) ≥ c` bounds for every functional a nonzero on W=span(D_B), validate
thresholds and the rank≥2/effective-rank implications, and state gaps honestly.
**No Θ(C7) claim; recurrence-only; corridor unchanged.** Pinned Python used throughout.

## Headline results

1. **Scope correction (confirmed independently).** `W = span(D_B)` is strictly
   smaller than `ker K_B` for all three B:
   * n21: D=7721, rank(W)=**13**, ker dim 14 (codim 1), Z=7.832192218161072;
   * n24new: D=22755, rank(W)=**14**, ker dim 16 (codim 2), Z=10.509473441956604;
   * n30new: D=355543, rank(W)=**19**, ker dim 20 (codim 1), Z=18.92239902041133.
   Hence the literal claim over `a∉rowspace(K_B)` is false/trivial (H=1 for
   `a∈W^⊥`, including extra directions not in rowspace K_B when W⊊ker K_B).
   All H bounds below are over **a with a|_W≠0** (equivalently a not in the
   annihilator of W). The relevant probability is `P_B(a·Y≠0)` on `Y~p_B`.

2. **Plain low-weight basis bound fails.** Greedy low-weight bases require
   weight-7 rows for ALL three B (n21 weights [3,4,4,4,5,5,5,6,6,6,6,7,7];
   n24new [3,4,4,4,4,5,5,5,6,6,6,6,7,7]; n30new
   [3,3,4,4,4,5,5,5,5,6,6,6,6,6,6,6,7,7,7]). Pair masses at weight 7:
   q7(n21)=.00413969, q7(n24)=.00308511, q7(n30)=.00171347, all far below
   c21=.01054039 and c12=.06817573. So the basis-only "min pair mass" argument
   cannot prove either threshold (matches PodS Phase99 w1 weight-7 failure).
   A finite MILP probe on n21 confirms the same: min weighted cocircuit over
   E={w≤7} is q7=.00414 (singleton cocircuit); over E={w≤9} only .02073.

3. **Rigorous certificates (new).** Using a forced-zero branch-and-bound on
   W-coordinates with leaf enumeration of F^⊥ (scripts/06_dfs_coord.py), we
   prove **for every linear functional a with a|_W≠0**:
   * B=n21:   P_B(a·Y≠0) ≥ **0.07**  (exact c12=.06817573 also proved directly, 2450 nodes; c=.07, 2827 nodes)
   * B=n24new: P_B(a·Y≠0) ≥ **0.07** (exact c12 also proved directly, 11683 nodes; c=.07, 13186 nodes)
   * B=n30new: P_B(a·Y≠0) ≥ **0.02** (c=.02, 16562 nodes; exact c21 and c12 also attempted)
   All leaf checks over F^⊥ found minimum outside mass .090918980026475…,
   matching Phase99 H*=.909081019973541 (H_W=1−.09091898…).
   Float decision margins are recorded and ≥1.15e-6 (force) / ≥3.33e-5 (mass prune),
   far above accumulated float error (~1e-13); rank/pruning arguments are exact F7.

4. **Exact thresholds.** With pinned tokens
   δ21=.000595336259903839…, loss_min21=.05588606702367638,
   δ12=.0035518952554371985, loss_min12=.04854721834766851:
   * `c21 = δ21/(δ21+loss21) = 0.010540394276586788662129873793612020776337703425644686…`
     and `Hthr21 = loss21/(δ21+loss21) = 0.98945960572341321133787012620638797922366…`
   * `c12 = δ12/(δ12+loss12) = 0.0681757329404058142500384434416602911431580743762254575…`
     and `Hthr12 = loss12/(δ12+loss12) = 0.93182426705959418574996155655833970885684…`
   (brief's .98946/.93184 are rounded; lead messages .068158/.931841 were slightly off).

5. **Conditional rank implications (correct split).** Let U:F7^{nB}→F7^{rA},
   W=span(D_B), r_A∈{7,4} for A=n21/n12. Expected gain satisfies
   `gain ≤ δ_A·(1−P_bad) − loss_min_A·P_bad` with `P_bad=P(UY∉span(t_A))`.
   * If `U(W) ⊄ span(t_A)` (in particular any `rank(U|_W)≥2`), choose β vanishing
     on t_A but nonzero on U(W); put a=U^Tβ. Then a|_W≠0 and
     `a·y≠0 ⇒ Uy∉span(t_A)`, so `P_bad ≥ P_B(a·Y≠0) ≥ c_proven(B)`.
     If c_proven(B) > c_A:=δ_A/(δ_A+loss_min_A), the gain upper bound is
     **strictly negative**: δ_A(1−c)−loss_min_A c < 0.
   * If `U(W) ⊆ span(t_A)` (includes effective rank 0 or effective rank1 maps
     collinear with t_A, i.e. U≈a⊗t_A on W), the hyperplane/cocircuit bound gives
     nothing: these are the **effective rank≤1 collinear** cases and must be
     handled separately (rank1 search, not covered here). Note rank(U|_W)=1 with
     image vector not parallel to t_A IS covered by the same a=U^Tβ argument.
   * Ambient rank≥2 is insufficient: only the restriction U|_W matters (this was
     the lead's scope warning; verified).

6. **What is proven for which outer/B pair.**
   | outer A | B=n21 | B=n24new | B=n30new |
   |---|---|---|---|
   | A=n21 (c21=.0105404) | strict negative (c=.07>c21) | strict negative (c=.07>c21) | strict negative (c=.02>c21) |
   | A=n12 (c12=.0681757) | strict negative (c=.07>c12) | strict negative (c=.07>c12) | **GAP** (only c=.02 proven; need >.068176) |
   For outer A=n21, all B∈{n21,n24new,n30new} are rigorously excluded for
   U(W)⊄span(t_A). For outer A=n12, B=n21 and B=n24new are rigorously excluded;
   B=n30new remains open at this threshold. The c=.07 DFS on n30new did not
   complete in 120 s; c=.0681757 at n30new also timed out in earlier (incomplete)
   runs. No counterexample with outside mass <c12 was found; leaf minima stay
   at .09091898. **No false claim is made for (A=n12,B=n30new).**

## Method detail (sounds)

For B, D_B={y∈{-1,0,1}^n: K_B y=0}, pairs ±y (zero row ignored), pair masses
`q_w=2u^w/Z_B`, `u=1/(2cos(π/7))`, `Z_B=1+2Σ_pairs u^{wt}`. The proof searches
for a nonzero functional a on W with Σ_{pairs:a·y≠0} q_y < c:
* order pairs by decreasing q; maintain F (pairs decided zero) and S (decided nonzero);
* remaining budget b=c−Σ_{S}q. Every undecided pair with q≥b MUST be zero, else total≥c;
  add it to F;
* if any s∈S lies in span(F), branch impossible (a vanishes on F ⇒ a(s)=0);
* if rank(F)=dim W, branch closes (a=0 contradiction);
* when codim(F) = dim W−rank(F) ≤ emax (3 for n21/n24, 3 used for n30 c=.02), enumerate
  every projective a∈F^⊥ and verify its outside mass (respecting S constraints);
* otherwise branch next undecided pair: zero / nonzero (if mass<c).
This is an exhaustive finite certificate: all branches close by rank, leaf solver,
or mass prune. Certificates stored in outputs/06_coord_*.json.

Note on `min_mass_leaf`: the minimum mass seen over enumerated leaf functionals is
.09091898002647511 for all three B; this matches Phase99's search H* and is not
needed for the bound, only corroboration.

## Gaps / honesty
* (A=n12, B=n30new) rank/effective-rank covering remains unproved; c=.02 only.
* Rank1 collinear / effective rank1 maps with U(W)⊆span(t_A) are outside this
  bound (rank1 search in other workers).
* Threshold constants rely on pinned Phase95/99 loss_min and δ tokens; no new
  high-precision recomputation of outer spectra was attempted here (n21 loss_min
  matches Phase99 w3 .05588606702367638; n12 values from Phase95 brief/outputs).
* Early exploratory files using a missing zero-row/factor-2 Z were discarded;
  all final outputs use Z=1+2Σ_pairs u^w and were revalidated by 07_validator.py
  (66/66 checks PASS; gaps documented).

## Files
* scripts/00_explore.py, 01_build_B.py, 02_mass_table.py — D_B construction/stats/Z/weights.
* scripts/03_forced_dfs.py, 04_milp_probe.py, 05_dfs_opt.py [exploratory; 03/05 superseded].
* scripts/06_dfs_coord.py — final certificate generator.
* scripts/07_validator.py — validator; outputs/07_validator.json (66/66 PASS, gaps listed).
* outputs/01_B_stats.json, outputs/06_coord_*.json, outputs/07_validator.json.
* submission.json / submission.md.
