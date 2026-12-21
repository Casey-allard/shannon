# Pod S — Phase 11 LEDGER (task-101, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, NEGATIVE, OPEN. All writes under
`runs/phase11/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| Y1 | t/Gibbs identities/kernel stationarity | PROVED/VERIFIED (w1,w4,w5) | m=θ^{-n}, t=p/m∈[0,1], W^{⊗n}t=1, Σt=θ^n; K(x,y)=t_yW_xy row-stochastic, stationary t; q marginals p; H−L=m(−Σt ln t); H(Y|X)=H−L+nΛln(1/u1); CE= mΣt h_bin(t)−nΛln1/u1 ≤H−L. Verified hyperplane residuals ~4e-16. |
| Y2 | **CE positivity FALSE at uniform** | **PROVED/NEGATIVE** | p=1/7^n∈P_n; t=(θ/7)^n; Λ=.5260475418; nΛln=.3097697262n; CE n1 +.382020, n2 −.08683245, n3 −.59025036, n4 −1.03921421, n5 −1.43594052; actual gap .74664826n; CE→−∞. w1/w4/w5 independent. CE bound alone cannot prove positivity/gap. |
| Y3 | CE at p_H/n3 vertices/mixtures | NEGATIVE | p_H CE +.11745586 < weak target .2248616 & strong .2940346; n3 max-atom vertex CE −.0111313; w2 15 random n3 vertices all CE negative (min −.061648,max −.003139); w5 coset mixtures all negative (min −.555359714); actual H/collision pass. n1 p1 CE+.24294; n2 p2 +.26373. |
| Y4 | n2 random vertices CE | NUMERICAL | w1 100 random CE min.136838 max.257588 (2 below weak .149908); w5 30 random CE∈[.150213,.239772] positive; all actual gaps pass. |
| Y5 | **n2 exact p_x≤θ^{-2} and filler entropy** | **PROVED (w3)** | t_x≤1 since t_x=1−Σ_{y≠x}W_xy t_y, W diag1 nonneg ⇒p_x≤θ^{-2}=.09085197228222658 exact algebraic, attained; matches LP to1.8e-16. Filler k=11,r=.0006283048955: H≥−11m lnm−rlnr=2.4016489393520914>L2=2.398523775160116 by .0031251642. Exact weaker H≥2lnθ for n2; NOT 17/16L2=2.5484315111 (short .14678257). |
| Y6 | n2 target arithmetic | VERIFIED | (17/16)*2lnθ=2.5484315111 ≠ L2=2.3985237752; w3 flags task text. Collision target ||p||²≤7^{-4/3}=.0746797084 (||t||²≤9.04761046); sampled max .06317315631 (||t||²=7.65356644), minH2.846534; no global cert; Qhull incomplete. |
| Y7 | n3 t-space random search | NUMERICAL negative | w2 80 vertices minH4.46765307 maxcollision .01371947 support125; all pass; p_H equality1/49,H2ln7; no counterexample. |
| Y8 | n4 t-space one vertex | NUMERICAL negative | w2 one vertex H6.1359 collision.002577 support625 tmax.7723; passes floor5.1891 and target.00557706; sparse-W LP ~18s feasible; only one vertex. |
| Y9 | Uniform Gibbs kernel spectrum | VERIFIED (w4) | K=(θ/7)^n W^{⊗n}: eigenvalues 1,.801938×2,.356896×2,0×2; spectral gap .1980622642. Simple spectral-gap/entropy-decay bound did not reach target; actual H(Y|X) uniform n3 3.1694 vs diagonal atom .3391; off-diagonal mass carries entropy. |
| Y10 | Attempted bounds/obstructions | OBSTRUCTION | concavity of h gives no lower bound on mΣt h(t); even Λ≤Λ0=.5260 gives nΛln≤.3098n cannot beat term→0 at uniform. Need full conditional distribution K(x,·) support/weights, entropy contraction/LSI valid all P_n, or another inequality. No new t inequality beyond Wt=1,0≤t≤1. |
| Y11 | **Positive entropy gap/collision targets** | **OPEN** | ||p||²≤7^{-2n/3}, H≥(2/3)nln7, weak H≥(17/16)L_n all unproved; no counterexample n≤4. CE route dead; n2 filler short. |
| Y12 | s>u1 extension | OPEN/not attempted | face-specific; needs H≥(17/16)L with L≤nlnθ. |
| Y13 | w5 audit | PASS with CE discrepancy | identities, uniform CE negative (n1..5 values), p_H, coset mixtures, n2 vertices, n3 sparse, w3 values; CE positivity false flagged; H−L≥CE holds; pass true. |
| Y14 | No Θ claim | VERIFIED | corridor unchanged 3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only claim. |

## One-line Phase-11 outcome
Gibbs/t identities verified; **diagonal-atom CE bound is insufficient**
(uniform n≥2 CE negative, n3 p_H below targets, n3 vertices/mixtures negative);
n2 exact p_x≤θ^{-2} and filler H≥2.40165>L2 but short of 17/16L2; t-space
n3/n4 searches no counterexample; targets OPEN; corridor unchanged.
