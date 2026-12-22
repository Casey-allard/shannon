# LEDGER (Phase 33) — Pod E, task-167

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-33 results | Status |
| :--- | :--- | :--- | :--- |
| B1 | **barG distribution-free worst case** | Equals base G2 exactly. Any Y∈(0,ln3) realizable by support3 q=(1−2t,t,t), C=1−4t+6t² spans(1/3,1); adversary all prefixes s=3 ⇒ barG=G2. ΣG2=.019878462866,RJ+Σ=−.000944107234<0 short .000944107234. Actual crystal barG .027110716433/RJ+.006288146333 relies mixed s1/s2/s3 crystal-specific. w1 explicit positive Gauss two-point moment-matched adversaries residual≤1e−16 at n9 levels; random tests barG≥G2 fixed moments. w3 confirms. docs present | **obstructed/refuted distribution-free** |
| G3 | **3-moment G3 distribution-free/local** | G3 moment-dependent not distribution-free positive: constant Y gives g=G3=0, no universal c from G3 alone. n9 raw ΣG3 .02708508727192; conservative adjusted .0270850523742066; RJ+ .00626248227448>0,c3 .0006958313638>0; uniform adj RJ+.0062624771718,c3.000695830796. Capture99.55% gap residual2.8276e−5 vs R2. Formula Hermite q≤e−y,f4>0,p=(1−γ/√(γ²+4))/2,d=√(v/(p(1−p))),a=μ−pd,b=μ+(1−p)d,G3=μ+ln[(1−p)e−a+p e−b]. All7 crystals pass conservative: H.081251211,n6leadK.190225595,n6K*.030747078,n9.00626248,n12K*K*.061494156,n15K*+n9shear.037009545(level10 nodes outside[0,ln3] G2 fallback flagged),n15lead+n9shear.196488072. w2/w3 agree raw. docs present | **local n9 positive; no distribution-free positive/all-n proof** |
| M1 | **Moment realizability** | n9 levels satisfy 0≤μ≤L,v≤μ(L−μ),2×2 Hankel PSD,0≤m3≤min(L²μ,Lm2); no moment-cone obstruction. Raw G3 corrected downward; G3 not jointly convex, node feasibility can fail. all-n needs KKT/crystal moment bounds | **checked; open** |
| O1 | **Obstruction quantified** | Distribution-free barG shortfall .000944107234 (RJ+−.000944107234); actual crystal barG margin .006288146333; G3_adj margin .006262482274 residual2.8276e−5; support-class/moment structure; no distribution-free/moment inequality closing it known | **quantified** |
| M2 | **Missing** | distribution-free support/moment inequality universal positive margin/cn; KKT/moment bounds from crystal constraints; interval cert; w5 review of w4 salvage; w4 robust SLSQP minimizer table not delivered (run killed; docs/adversarial_summary present); no invalid support-E L; no unconditional Theta bound | **open** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ | **conditional** |
| A1 | **Audit** | w1/w2/w3 docs present; w2/w3 independently agree n9 raw G3 .02708508727192; w1/w3 agree worst-case barG=G2 .019878462866. w4 docs/adversarial_summary now present (salvage: worstcase barG=G2 short, G3 local positive, SLSQP robustified partial no minimizer table, original OverflowError); w5 PASS2/2 docs present; independent n9/barG/G3/all7 match; w4 partial not accepted by w5 | **partial audit** |

## Verdict

- **Neither barG nor G3 can be made distribution-free/all-n positive with
  current info. barG worst-case collapses exactly to base G2
  `.019878462866`, R_J+ short `.000944107234`; actual crystal gain
  `.006288146333` is crystal-specific.**
- **G3_adj is valid local n9 certificate: RJ+ `.006262482274`, c3
  `.000695831364`, residual `2.8276e−5`; all7 tested crystals pass
  conservative G3; not distribution-free positive (constant Y g=G3=0), no
  all-n moment/KKT bound. No R2/Rphi counterexample; no invalid support-E L;
  no unconditional Theta bound; corridor unchanged; EOH out of scope.**
