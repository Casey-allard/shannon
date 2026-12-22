# PHASE 33 RESULTS — Pod E: neither barG nor G3 is distribution-free/all-n positive; barG worst-case collapses to G2 (short .000944), G3_adj local n9 margin .006262482274

**Program:** Shannon C7 first-principles program · **Phase:** 33 (goal round 32)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-167`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Answer / headline

**Neither support-conditioned barG nor the 3-moment G3 envelope can be made
distribution-free/all-n positive with the current information.** Obstruction
quantified; no all-n proof; no R2/Rphi counterexample.

1. **barG worst-case = base G2 exactly** (w1 w3). Any `Y∈(0,ln3)` is
   realizable by a **support-3** `q=(1−2t,t,t)`, t∈(0,1/3),
   `C=1−4t+6t²` spans `(1/3,1)`. An adversary puts **all prefixes in support
   class s=3** (a3=1); then
   `barG_i=μ_i+ln exp(G2(μ_i,v_i;ln3)−μ_i)=G2_i`, exactly. At n9 moments
   ΣbarG_worst=ΣG2=`.019878462866`, **R_J+ΣbarG_worst
   =−.000944107234<0** (short `.000944107234`). Actual n9
   ΣbarG=`.027110716433`/R_J+`.006288146333` relies on crystal-specific mixed
   support classes s1/s2/s3; the support-conditioning gain is not
   distribution-free. w1 explicit positive Gauss two-point moment-matched
   adversaries (m1,m2,m3 residual≤1e−16): L1 `.79296@.165619/.20704@.336584`;
   L2 `.10971@.017353/.89029@.570839`; L3 `.55499@.166521/.44501@.243341`;
   L5 `.15208@.048367/.84792@.361116`. Random abstract tests found barG≥G2
   for fixed moments, so G2 is the worst case.
2. **G3 is moment-dependent, not distribution-free positive** (w2/w3). G3
   uses global `(μ,v,m3)`; constant Y gives g=G3=0, so no universal positive
   constant from G3 moments alone. **At n9:** raw ΣG3 `.02708508727192`;
   conservative dual-adjusted ΣG3_adj `.0270850523742066` (w2), **R_J+adj
   `.00626248227448>0`**, `c3=.0006958313638>0`; our uniform1e−8 active
   adjustment gives RJ+`.0062624771718`, c3 `.000695830796` (w2; all
   positive). G3 captures **99.55% of actual gap** (residual `2.8276e−5` vs
   R2; w2 says 99.896% of actual gap shortfall `2.824e−5`) — local n9
   certificate only, no all-n proof.
3. **G3 all7 tested crystals pass conservative RJ+G3_adj>0** (w2): H n3
   `.081251211`; n6 leadK `.190225595` (raw `.190225625`); n6 K* `.030747078`;
   n9 `.00626248`; n12 K*⊕K* `.061494156`; n15 K*+n9shear `.037009545` with
   level10 Gaussian nodes outside[0,ln3] using valid G2 fallback (flagged;
   raw incl fallback `.078230315`); n15 lead+n9shear `.196488072`. No nodes
   outside elsewhere. G3 not jointly convex; node feasibility can fail; no
   exact algebraic/interval cert.
4. **Moment realizability no obstruction at n9** (w3): all levels satisfy
   `0≤μ≤L`, `v≤μ(L−μ)`, 2×2 Hankel PSD, `0≤m3≤min(L²μ,Lm2)`; no moment-cone
   obstruction. Raw G3 slightly exceeded actual gaps and was corrected
   downward; conservative G3_adj valid.
5. **G3 formula (w2):** cubic Hermite `q≤e^{−y}` since f⁽⁴⁾>0;
   `p=(1−γ/√(γ²+4))/2`, d=√(v/(p(1−p))), a=μ−p d, b=μ+(1−p)d,
   `G3=μ+ln[(1−p)e^{−a}+p e^{−b}]`, valid if nodes in[0,ln3]. Raw
   unadjusted G3 corrected downward.

## 1. Audit / missing

w1 worst-case barG/G2 obstruction and explicit adversaries; w2 G3 all7
crystals; w3 analytic obstruction/moment cone; w2/w3 independently agree
n9 raw ΣG3 `.02708508727192`; w1/w3 agree worst-case barG=G2
`.019878462866`. **w4 crashed OverflowError in Gsafe(mu,v,L) (`exp(v/d)`
d≈0) before docs/output JSON; no README/submission/adversarial results
delivered at final (outputs/scripts partial log only). w5 docs missing at
final (outputs/scripts only; no PTC report delivered).** Recorded honestly.
Missing: distribution-free support/moment inequality yielding universal
positive margin/`c n`; KKT/moment bounds from crystal constraints; interval
cert; w4 adversarial minimizer table/w5 full audit. No invalid support-E L. No
R2/Rphi counterexample; R_J/R_full already refuted; H−L positive; no
H−L/TRMI refutation. If uniform R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒
TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification unchanged:
K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
Corridor unchanged; EOH out of scope.
