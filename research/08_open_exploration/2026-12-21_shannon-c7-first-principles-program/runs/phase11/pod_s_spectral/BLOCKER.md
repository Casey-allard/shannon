# Pod S — Phase 11 BLOCKER (task-101, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: continue u1-face collision `||p||²≤7^{-2n/3}` /
entropy floor `H≥(2/3)nln7`; exploit Gibbs/CE at u1; proof or counterexample.

## PROVED/VERIFIED in Phase 11

1. t/Gibbs identities: m=θ^{-n}, L_n=nlnθ, t=p/m∈[0,1], W^{⊗n}t=1,
   Σt=θ^n; K(x,y)=t_yW^{⊗n}_{xy} row-stochastic, stationary t (normalized
   p=mt); q marginals p. Exact `H(p)−L_n=m(−Σ t_x ln t_x)`; `H(Y|X)=H−L+
   nΛln(1/u1)`; CE bound `H−L≥mΣ t_x h_bin(t_x)−nΛln(1/u1)`.
2. **CE positivity FALSE.** Uniform p=1/7^n∈P_n: t=(θ/7)^n, Λ=.5260475418;
   nΛln1/u=.3097697262n; CE values n1 +.382020, n2 −.08683245, n3 −.59025036,
   n4 −1.03921421, n5 −1.43594052; actual gap .74664826n>0; asymptotically
   CE→−∞. At p_H n3 CE=+.11745586 < weak target .2248616 & strong .2940346.
   n3 max-atom vertex CE −.0111313, random n3 vertices all negative CE (min
   −.061648, max −.003139), coset mixtures negative CE (min −.55536); all
   actual H/collision pass. n2 random vertices CE sometimes below weak target.
   H−L≥CE remains true; CE alone cannot prove positivity/gap.
3. n=2 exact analytic: t_x≤1 ⇒ p_x≤θ^{-2}=.09085197228222658 (attained);
   filler entropy k=11,r=.0006283049 gives H(p)≥2.4016489393520914>L2=
   2.398523775160116 by .0031251642: exact proof weaker H≥2lnθ for n=2;
   NOT 17/16L2=2.5484315111 (short .14678257). Target arithmetic warning.
4. t-space/Gibbs random search: n3 80 vertices minH4.46765307 max collision
   .01371947 support125; n4 one vertex H6.1359 collision .002577 support625;
   all pass; p_H equality1/49,H=2ln7; no counterexample n≤4.
5. Uniform Gibbs kernel K=(θ/7)^nW^{⊗n} eigenvalues 1,.801938×2,.356896×2,
   0×2; spectral gap .1980622642; simple spectral gap insufficient. Actual
   H(Y|X) at uniform n3 3.1694 vs diagonal atom .3391; need full conditional
   entropy/support/spectral/LSI bound.
6. No new t-kernel inequality beyond Wt=1, 0≤t≤1; no proof/counterexample.

## REMAINING BLOCKERS

### B1. Main: positive entropy gap / collision bound
Prove/refute ||p||²≤7^{-2n/3}, H≥(2/3)nln7, or weak H≥(17/16)L_n at u1.
CE diagonal bound is too weak (negative at uniform n≥2 and n3 vertices).
Need a genuinely stronger entropy inequality on full Gibbs kernel K (support
size3^n, weights t_yW_xy), entropy contraction/log-Sobolev valid for all P_n,
or nonlinear/support/polynomial method. No proof/counterexample.

### B2. CE route obstructions
Uniform full-support gives CE RHS→−∞ while H−L=.74665n. p_H CE .11746 below
weak .22486 and strong .29403. n3 max-atom/random vertices and coset mixtures
CE negative though H/collision pass. Any proof via CE must use a sharper
lower bound on H(Y|X) than diagonal atom; CE positivity cannot be claimed.

### B3. n=2 exact/global
Exact p_x≤θ^{-2} and filler bound H≥2.40164894>L2, short of 17/16L2 by
.14678257; collision ||p||²≤7^{-4/3}=.0746797084 (||t||²≤9.04761046) open;
sampled max .06317315631, minH2.846534; Qhull/global cert incomplete.
Top1/top2 LP masses saturate; if t_x=1 neighbors forced zero; need
higher-order t constraints.

### B4. n≥3 structure/counterexample
No counterexample n≤4; n3 hyperplane equality/isolated; 8 allowed lines/0
planes; n4 only one t-space vertex and structured products. Any n3 support
<49 or nonuniform support49 refutes entropy floor; sparse search negative.

### B5. s>u1 / Θ claim
s>u1 not attempted; u1 face specific; s>u1 needs H≥(17/16)L with L≤nlnθ.
Corridor unchanged 3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only
Θ claim.

## Single most important blocker to carry forward

> **The Gibbs diagonal-atom CE bound is dead as a uniform proof (CE≈−.59 at
> uniform n=3, negative at n3 vertices/mixtures, below targets at p_H). Need
> a sharper bound on full conditional entropy H(Y|X) via K=t_yW^{⊗n}_{xy},
> support/weights/spectral gap/LSI, or a different nonlinear entropy bound
> for H−L=mΣ t_x ln(1/t_x); n=2 exact filler gives only H≥2.40165<17/16L2.**
