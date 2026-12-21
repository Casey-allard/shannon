# LEDGER (Phase 20) — Pod E, task-129

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `valid`, `corrected`, `unproved`, `open`, `negative`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-20 results | Status |
| :--- | :--- | :--- | :--- |
| C1 | **c_cap retraction/correction** | Pod V: mixture 0.8H×H+0.2H2×H2 R_full=.11489899 wrong (double-counted p_y). Correct C_full=.199885639488,target=1.206808258269,R_full=.403201620267,R_full/6=.06720027>c_H=.027083737,R_rep=.502365052926; roots at cH A=.711868/B=.786078<1. c_cap=.01914983 and root>1 claims RETRACTED; use cH=.02708374 only. H remains tightest per-coordinate R_full .08125121/3=.02708374; H/H×H saturate root1. Corrected mixture λ-grid endpoints .16250242; λ=.1/.9 .26063433;.2/.8 .40320162;.3/.7 .56579822;.4/.6 .70302832;.5 .75822127; endpoints minimum no lower cap. Phase19 record .11489899→.40320162 | **corrected; c_cap retracted** |
| E1 | **Finite-DAG Bellman equivalence** | W_A=E[∏remaining C|π] A-harmonic; W_B=Csuf=E[∏remaining q_j(Y_j)|π] B-harmonic; W terminal1; Vρ=ρ^{-(n-i)}W gives TVρ=ρ³Vρ, terminal1, root=E Z/ρ^n(A) or C_full/ρ^n(B)=exp(−R+nc). Any nonnegative super-solution TV≤ρ³V,Vterminal≥1: Eproduct·Vterminal≤ρ^nVroot; with Vroot≤1 target. Min root over super-solutions terminal≥1 exactly Eproduct/ρ^n; normalized certificate iff R≥cn. Arbitrary-V LP circular/equivalent; full indicator basis includes Vρ; no no-linear-indicator theorem, low-degree restriction only | **proved** |
| L1 | **LP roots at cH** | n1/n2/n3 LP min roots equal exact backward harmonic Eproduct/D ≤6e−15; slack≤2.2e−15; all≤1 at cH. Roots A/B p1 .837013; p1² .700590; p2 .819230/.813225; S20 .861070/.855459; p1³ .586403; p1⊗p2 .685706/.680680; H1; Hdef .918173; uniform .131395; S62 .859173/.851871; S65 .843443/.836747; p* .863316/.854621; p2² .671137/.661335; S20² .741442/.731810; p1⁴ .490826; corrected mixture A .711868/B .786078. H tightest per-coordinate; no root>1 at cH | **lab exact** |
| V1 | **Nonconstant harmonic V** | n3 VA(x)=M0(x)/ρ³, VB(x)=Cx/ρ³; TV=ρ³V identically. Ranges H[1,1] constant; Hdef[.91817,.91817]; p1³[.07954,1.64022] root.58640; p1⊗p2 VA[.13215,1.35870]/VB[.12406,1.35545]; S62 VA[.31998,1.40364]/VB[.27252,1.40364]; S65 VA[.26852,1.41870]/VB[.24466,1.41870]; p* VA[.16255,1.32299]/VB[.14732,1.32299]. Individual V(prefix) may >1 though weighted root≤1; V=1 fails pointwise p1⁴/p1⁶ (x=5 triple M=1 ratio1.64022) while harmonic V fixes; H constant, others nonconstant root<1 leaves1 | **lab/potential fit** |
| O1 | **No strict contraction/uniform proof** | W_A/W_B harmonic eigenvalue1; scaled equality; V=E remaining product only ρ=1; Csuf=W_B not strict; no p-independent low-degree V root≤1 found; no positive-prob cycle/path post-correction violating R_full/R_rep; no R_full≤0/R_rep≤0; all tested positive. Arbitrary-V LP circular per E1. Missing direct uniform E[∏C]≤ρ^n (R_rep) or C_full≤ρ^n (R_full) with ρ³≤exp(−3Λln1/s−3c_H), or normalized Bellman potential, via global cross-coordinate/KKT/optimization; or cycle counterexample (none) | **open** |
| K1 | **Conditional chain** | uniform R_full≥c_H n or R_rep≥c_H n ⇒ H−L≥c_H n ⇒ TRMI(c_H/lnθ)>0 ⇒ conditional Θ<θ; β≈.02258. All conditional/unproved | **conditional** |
| A1 | **Audit** | w5 phase20 corrected cH-only audit see member report; w1 LP, w2 corrected n6/mixture, w3 equivalence/corrections, w4 harmonic V ranges/λ-grid. No c_cap; corrected all values | **audit** |

## Verdict

- **c_cap=.01914983 RETRACTED; corrected mixture R_full=.40320162/R_rep
  .50236505, roots A .711868/B .786078; cH=.02708374 stands; H tightest
  per-coordinate R_full .02708374; H/H×H saturate root1.**
- **Finite Bellman potential exists as exact harmonic `V_ρ`, with root
  `exp(−R+nc_H)≤1` at all corrected tested points; LP min roots equal it;
  nonconstant V fixes V=1 pointwise failures. But arbitrary-V LP is
  equivalent/circular to the target; no strict potential or p-independent
  low-degree contraction; no uniform proof; no positive-prob cycle or
  R_full≤0 counterexample.**
- No unconditional Theta bound; corridor unchanged; EOH out of scope.
