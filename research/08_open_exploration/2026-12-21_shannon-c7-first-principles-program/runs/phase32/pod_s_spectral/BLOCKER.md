# Pod S — Phase 32 BLOCKER (task-165, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: build sharp 3-moment/skewness or atomic envelope with
Y∈[0,ln3]; test whether ΣG exceeds −R_J at n9/all crystals; attempt per-level
proof. No finite-only Θ claim.

## VERIFIED — MAIN RESULT

1. **Baseline n9 K9** rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],
   [0,0,0,0,0,0,1,2,3]]: D39,K343/342 nonzero,hitting0 bad; E[a]
   2.801243955545724,target1.6495478150368095,C_full.1915275531742883,
   R_full+.003175784868794,R_J−.020822570099730,R2.006290758767103,
   R_phi.516431574789006,H−L9.8821039061113574. C_i∈[.530629349,1],
   Y_i∈[0,.633691526]⊂[0,ln3=1.098612288668].
2. **Sharp 3-moment envelope G3 passes at baseline:** Y∈[0,L3=ln3],
   μ,v,κ3 central; γ=κ3/v^{3/2}, p=(1−γ/√(γ²+4))/2, d=√(v/(p(1−p))),
   a=μ−p d,b=μ+(1−p)d; if0≤a<b≤L3, G3=μ+ln[(1−p)e^{−a}+p e^{−b}]
   (p weight at b). Extended T-system Wronskian12e^{−y}>0; Hermite cubic q at
   a,b has f(y)−q(y)=e^{−ξ}/24(y−a)²(y−b)²≥0⇒q≤f; E[f]≥E[q]=two-point
   value; equality iff actual law exactly two-point on{a,b}. Baseline nodes:
   i1 deterministic; i2 γ1.446049,p.207041,a.165619,b.336584,G3
   .002319436705825 (=actual); i3 γ−2.497611,p.890289,a.017353,b.570839,
   G3 .017264762491057 (actual .017281463891,gap1.67014e−5); i4 γ.221295,
   p.445012,a.166521,b.243341,G3 .000726520848139 (actual .000726528389,
   gap7.54e−9); i6 γ−1.937696,p.847916,a.048367,b.361116,G3
   .006774367226907 (actual .006785899881,gap1.15327e−5).
   **ΣG3=.027085087271928432**; actual Σg=.027113328866836678; loss
   2.824159490824596e−5 (0.104%; G3 captures99.896%). **R_J+ΣG3=
   +.0062625171721948925>0; margin ΣG3−(−R_J)=+.006262517172>0 ⇒ PASSES
   ΣG≥−R_J test and certifies R2≥+.006262517>0.** c3=(RJ+ΣG3)/9=
   .0006958352413549881; c0=R2/9=.0006989731963447839; c0−c3=3.137955e−6.
   w5 conservative dual-adjusted G3_adj sum .02708505237420658; RJ+sum=
   .00626248227448>0; c_env3=.0006958313638>0; all G3_adj≤actual. w5
   final audit pass:true,audit_complete:true. **w2 raw LP sum .027085378887
   overestimates levels1,3 by~8e−8 due dual tolerance; not valid lower bound
   as printed; corrected by w3 Hermite/w5 adj.**
3. **G2 comparison:** mean+variance with L=ln7 ΣG2=.015618537452,
   RJ+ΣG2=−.005204033<0 fail. L=ln3 ΣG2=.019878462866, RJ+ΣG2=
   −.000944107234<0 fail by .000944107234. Support-aware Lmax=.633691526
   ΣG2=.023962102, RJ+ΣG2=+.003139532>0 (baseline-specific). Atomic exact
   gaps Σg=.027113329 recovers R2 exactly (data-specific). w4 calls
   G_L3_sum .019878463, shortfall +.000944107>0; w4 is 2-moment/support G2,
   not 3-moment G3.
4. **Support Y∈[0,ln3] tested:** w1 n9 baseline minC .530629; n9 bestRphi
   minC .455594419 (global min tested), maxY .786152296<ln3; n9 orbit6/orbit5
   direct and n6 lead/orbit5 minC≥.488815; violation lists empty. n12
   per-atom not recomputed by w1; w4 support rows no violation. No tested
   crystal violates C_i≥1/3; structural all-crystal proof not supplied.
5. **All tested crystals pass G3:** n9 baseline is unique tested crystal
   failing G2(L3) (−.000944107); G3 passes +.006262517. Other negative-RJ
   tested crystals already pass G2(L3): n6 K* RJ−.020398,G2 .040928;
   n6 bestR2 RJ−.011569,G2 .027755; n12 K6star×2 RJ−.040796,G2 .081857;
   n15 n6star⊕n9R2 RJ−.041221,G2 .060807. Crystals with RJ>0 trivially pass
   ΣG≥−RJ (G≥0). Random n6 scan647 planes positive_shortfall_count0. Since
   G3≥G2 (more constraints), all pass G3; no counterexample. Complete n12
   per-atom not done by w1; w4 tested direct sums/support.
6. **Per-level proof attempt:** w3 conditional analytic/Hermite certificate
   given baseline moments/nodes: q≤e^{−y} via nonnegative remainder, q
   matches moments0..3, so E[e^{−Y}]≥two-point value; sums give
   R2≥RJ+ΣG3=+.006262517>0 (c≥.000695835) at this crystal. Dense q≤f max
   violation0; nodes inside [0,ln3]. Valid conditional certificate (float64
   moments; no rational-interval enclosure). Not a proof all-crystal/all-n:
   need uniform moments/node feasibility; when a,b leave [0,L3], boundary
   Radau/Lobatto principal representations replace formula and may weaken;
   no classification across all K/crystals/n; G3 nonconvex jointly. Residual
   slack from 3-atom levels i2,i5 (~1.67e−5,1.15e−5) and i3 (7.5e−9);
   4-moment/atomic could recover c0 but distribution-specific.

## REMAINING BLOCKERS

### B1. From certificate at one crystal to all-n/per-level proof
G3 passes baseline with c3=.000695835>0 but uniform proof
ΣG3≥−RJ+c n for all crystals/n absent; requires uniform control of per-level
moments μ,v,κ3, node feasibility 0≤a<b≤ln3, support C_i≥1/3, and relation
to RJ. Boundary nodes outside [0,ln3] need Radau/Lobatto formulas; no
all-crystal classification. G3 not jointly convex. c3 is empirical from
baseline moments; c0 residual slack3.14e−6/gap2.824e−5 from 3-atom laws.

### B2. Support Y∈[0,ln3] empirical only
w1/w4 tested n6/n9/n12/n15 atoms minC .455594>1/3; n12 per-atom not
recomputed; no structural proof C_i≥1/3 for all hitting-plane crystals/all n.
If some crystal has C_i<1/3, L=ln3 bound invalid; would need L=ln7 G3 version.

### B3. Exact/rational/interval proof & worker issues
w3 Hermite certificate uses float64 moments and dense grid q≤f check; no
rational/interval enclosure. w2 raw LP overestimates by~8e−8; corrected
downward; w2 wrote no final summary (fallback docs). w4 is G2 not G3;
w1 Phase32 moments correct (match w2/w5 ≤5.3e−13) but H_minus_L field wrong
−4.9556265 vs actual .882103906111; ignore that field. w5 final pass true.

### B4. No R2≤0/counterexample; R2≤Rphi
No R2≤0 found; G3 certifies positive R2 at baseline only, not global proof.
R_phi baseline .516432 positive; any all-n R2 proof must also control Rphi.
No finite-only Θ claim; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker to carry forward
> **3-moment/skew envelope WORKS at n9 baseline: G3 sum=.027085087272
> (conservative adj .027085052374) >−RJ=.020822570100 by margin+.00626252;
> certifies R2≥+.00626252>0,c3=.000695835 (99.55% of c0). G2(L3) failed by
> .000944107; third moment closes gap. Conditional per-level Hermite proof
> valid given moments/nodes (all inside [0,ln3]); all tested crystals pass
> G3 (n9 unique G2 failure). Remaining: uniform all-crystal/all-n moment/
> node/support proof, boundary-node formulas, rational enclosure; w1 H−L
> field wrong, w2 raw LP overestimate corrected, w4 is G2. No R2≤0; no
> finite-only Θ claim.**
