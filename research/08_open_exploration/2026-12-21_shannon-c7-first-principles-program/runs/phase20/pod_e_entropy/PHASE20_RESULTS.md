# PHASE 20 RESULTS — Pod E: finite Bellman potential LP equals harmonic root; no uniform contraction; c_cap retracted, c_H=.02708374 stands

**Program:** Shannon C7 first-principles program · **Phase:** 20 (goal round 19)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-129`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Bottom line

1. **Finite-DAG Bellman equivalence proved (w3):** for either operator,
   `W(π)=E[∏remaining f_j|π]` (`A: f_j=C_j`; `B: f_j=q_j(Y_j)`) is harmonic
   `TW=W`, `W(terminal)=1`. `V_ρ(π)=ρ^{-(n-i)}W(π)` gives `TV_ρ=ρ³V_ρ`,
   terminal1, root `=E[Z]/ρ^n` (A) or `C_full/ρ^n` (B) `=exp(−R+n c)`.
   Conversely any nonnegative super-solution `TV≤ρ³V`, `V(terminal)≥1`
   gives `Eproduct·V(terminal)≤ρ^nV(root)`; with **`V(root)≤1`** target
   `R≥c n` follows. Minimum possible root over all super-solutions terminal≥1
   is exactly `Eproduct/ρ^n`; normalized certificate exists iff `R≥c n`.
   **Arbitrary-V Bellman LP is circular/equivalent to the target**, not an
   independent shortcut.
2. **URGENT Pod V correction applied — c_cap RETRACTED.** Phase-19
   non-product mixture `0.8H×H+0.2H2×H2` (`H2=ker((1,2,4)·x)`) had wrong
   `R_full=.11489899` (script double-counted `p_y`). Correct:
   `C_full=.199885639488`, `target=1.206808258269`,
   **`R_full=.403201620267`**, `R_full/6=.06720027>c_H=.027083737`;
   `R_rep=.502365052926`; roots at c_H: A `.711868`, B `.786078` (<1).
   **`c_cap=.01914983` is invalid/retracted; use `c=c_H=.02708374` only.**
   H remains tightest tested per-coordinate R_full
   `.08125121/3=.02708374`; H and H×H saturate root1 at c_H. No lower
   `R_full/n` found: corrected mixture λ-grid endpoints .16250242;
   λ=.1/.9 `.26063433`; .2/.8 `.40320162`; .3/.7 `.56579822`; .4/.6
   `.70302832`; .5 `.75822127` — endpoints minimum, no lower cap. Phase-19
   record `.11489899→.40320162`.
3. **LP fit at c_H (w1):** n1/n2/n3 min roots equal exact backward harmonic
   `Eproduct/D` to ≤6e−15; **all roots ≤1 at c_H**. Roots A/B:
   p1 `.837013`; p1² `.700590`; p2 A `.819230`/B `.813225`; S20
   `.861070/.855459`; p1³ `.586403`; p1⊗p2 `.685706/.680680`; H `1.0`;
   Hdef `.918173`; uniform `.131395`; S62 `.859173/.851871`; S65
   `.843443/.836747`; p* `.863316/.854621`; p2² `.671137/.661335`; S20²
   `.741442/.731810`; p1⁴ `.490826`; corrected mixture A `.711868`/B
   `.786078`. H remains tightest per-coordinate; no root>1 at c_H after
   correction.
4. **Nonconstant harmonic V (w4):** n3 `VA(x)=M0(x)/ρ³`, `VB(x)=Cx/ρ³`;
   `TV=ρ³V` identically. Ranges: H `[1,1]`; Hdef `[.91817,.91817]`; p1³
   `[.07954,1.64022]` root `.58640`; p1⊗p2 VA `[.13215,1.35870]`/VB
   `[.12406,1.35545]`; S62 VA `[.31998,1.40364]`/VB `[.27252,1.40364]`;
   S65 VA `[.26852,1.41870]`/VB `[.24466,1.41870]`; p* VA `[.16255,1.32299]`/
   VB `[.14732,1.32299]`. Individual `V(prefix)` can exceed1 though
   weighted root≤1; V=1 fails pointwise at p1⁴/p1⁶ (e.g. future x=5 triple
   M=1>ρ³(p1)=.609673 ratio1.64022), while harmonic V fixes it. For H V is
   constant; for all others nonconstant (root<1, leaves1), LP slack≤2.2e−15.
5. **No strict contraction/uniform proof/counterexample:** W_A/W_B harmonic
   eigenvalue1; scaled is exact equality; `V=E remaining product` only ρ=1;
   no p-independent low-degree V with root≤1 found. Full indicator basis
   includes exact `V_ρ`, so no "no linear-indicator potential" theorem;
   restriction meaningful only for low-dimensional features. No positive-
   probability cycle/path post-correction violating R_full/R_rep; no
   `R_full≤0/R_rep≤0`; corrected all tested R_full/R_rep positive. No uniform
   proof `R_full≥c_H n` or `R_rep≥c_H n`.

## 1. Status / missing lemma / audit

- `R_full` remains valid H−L lower bound; `R_full` not ordered vs R2 (see
  Phase 17/18 corrections). A/B operators: C_j collisions control E Z/R_rep;
  path probabilities q_j(Y_j) control C_full/R_full.
- **Missing lemma:** direct uniform `E_q[∏C_j]≤ρ^n` (R_rep) or
  `C_full=E_q[∏q_j(Y_j)]≤ρ^n` (R_full) with `ρ³≤exp(−3Λln1/s−3c_H)`, or a
  normalized Bellman potential with terminal≥1/root≤1, via global
  cross-coordinate/KKT/optimization; or positive-probability cycle/path
  product≥threshold violating R_full (none). Arbitrary-V LP returns harmonic
  root=exp(−R+n c_H), so it proves only per-point known margins, not uniform
  positivity; root≤1 at c_H is equivalent to the averaged bound at each
  tested point. No strict potential found; no uniform contraction.
- If uniform R_full≥c_H n or R_rep≥c_H n proved ⇒ H−L≥c_H n ⇒
  TRMI(c_H/lnθ)>0 ⇒ conditional Θ<θ via Phase-7 (β≈.02258). All conditional/
  unproved; no unconditional Theta bound.
- w5 phase-20 PTC audit summary (see member report). w1 LP n1–n3; w2 mixture/
  n6 corrected; w3 equivalence proof/corrections; w4 harmonic V ranges/λ-grid.
  Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
  (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
