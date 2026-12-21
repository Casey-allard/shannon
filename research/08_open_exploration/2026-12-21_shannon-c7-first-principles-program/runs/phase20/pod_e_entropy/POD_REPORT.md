# POD E REPORT — Phase 20 (goal round 19): finite Bellman potential = harmonic root (circular); c_cap retracted, no uniform contraction

**Program:** Shannon C7 first-principles program · **Phase:** 20 (goal round 19)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-129`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. URGENT Pod V correction — c_cap retracted; c_H=.02708374 stands

Phase-19 nonproduct mixture `0.8H×H+0.2H2×H2` had wrong `R_full=.11489899`
(script double-counted `p_y`). **Correct:** `C_full=.199885639488`,
`target=1.206808258269`, **`R_full=.403201620267`**, `R_full/6=.06720027>
c_H=.027083737`; `R_rep=.502365052926`; roots at c_H A `.711868`, B
`.786078` (<1). **`c_cap=.01914983` and all root>1/cap claims retracted; use
c_H=.02708374 only.** H remains tightest tested per-coordinate R_full
`.08125121/3=.02708374`; H and H×H saturate root1 at c_H. Corrected mixture
λ-grid endpoints `.16250242`; λ=.1/.9 `.26063433`; .2/.8 `.40320162`;
.3/.7 `.56579822`; .4/.6 `.70302832`; .5 `.75822127` — endpoints minimum,
no lower cap. Phase-19 record `.11489899→.40320162`.

## 2. Finite-DAG Bellman equivalence proved (w3)

`W_A(π)=E[∏remaining C|π]` A-harmonic; `W_B(π)=Csuf(π)=Σ_suffixK²
=E[∏remaining q_j(Y_j)|π]` B-harmonic; terminal1. `V_ρ(π)=ρ^{-(n-i)}W(π)`
gives `TV_ρ=ρ³V_ρ`, terminal1, root `=E[Z]/ρ^n` (A) or `C_full/ρ^n` (B)
`=exp(−R+nc)`. Any nonnegative super-solution `TV≤ρ³V`, `V(terminal)≥1`:
`Eproduct·V(terminal)≤ρ^nV(root)`; with `V(root)≤1` target follows.
**Min root over super-solutions terminal≥1 is exactly `Eproduct/ρ^n`;
normalized certificate iff `R≥cn`.** Thus arbitrary-V Bellman LP is
circular/equivalent to target, not independent shortcut. Full indicator basis
includes exact `V_ρ`, so no separate "no linear-indicator potential" theorem;
low-degree restriction meaningful only for low-dimensional features.

## 3. LP/harmonic potentials at c_H

LP n1/n2/n3 min roots equal exact backward harmonic `Eproduct/D` ≤6e−15
(w1), slack≤2.2e−15; all ≤1 at c_H. Roots A/B: p1 `.837013`; p1² `.700590`;
p2 `.819230/.813225`; S20 `.861070/.855459`; p1³ `.586403`; p1⊗p2
`.685706/.680680`; H `1.0`; Hdef `.918173`; uniform `.131395`; S62
`.859173/.851871`; S65 `.843443/.836747`; p* `.863316/.854621`; p2²
`.671137/.661335`; S20² `.741442/.731810`; p1⁴ `.490826`; corrected mixture
A `.711868`/B `.786078`. H remains tightest per-coordinate; no root>1 at c_H.

Nonconstant harmonic V (w4): n3 `VA(x)=M0(x)/ρ³`, `VB(x)=Cx/ρ³`;
`TV=ρ³V` identically. Ranges: H `[1,1]` (constant); Hdef `[.91817,.91817]`;
p1³ `[.07954,1.64022]` root `.58640`; p1⊗p2 VA `[.13215,1.35870]`/VB
`[.12406,1.35545]`; S62 VA `[.31998,1.40364]`/VB `[.27252,1.40364]`; S65 VA
`[.26852,1.41870]`/VB `[.24466,1.41870]`; p* VA `[.16255,1.32299]`/VB
`[.14732,1.32299]`. Individual `V(prefix)` can exceed1 though weighted
root≤1. V=1 fails pointwise at p1⁴/p1⁶ (future x=5 triple M=1>ρ³(p1)=.609673
ratio1.64022), while harmonic V fixes it. H potential constant; others
nonconstant root<1 leaves1.

## 4. No strict contraction / uniform proof / counterexample

W_A/W_B harmonic eigenvalue1; scaled equality; `V=E remaining product` only
ρ=1 tower identity; Csuf=W_B not strict. No p-independent low-degree V with
root≤1 found; no positive-probability cycle/path post-correction violating
R_full/R_rep; no `R_full≤0/R_rep≤0`; all tested positive. No uniform proof
`R_full≥c_H n` or `R_rep≥c_H n`. **Missing lemma:** direct uniform
`E_q[∏C_j]≤ρ^n` (R_rep) or `C_full=E_q[∏q_j(Y_j)]≤ρ^n` (R_full),
`ρ³≤exp(−3Λln1/s−3c_H)`, or normalized Bellman potential terminal≥1/root≤1,
via global cross-coordinate/KKT/optimization; or positive-probability
cycle/path product≥threshold violating R_full (none). Arbitrary-V LP returns
harmonic root `exp(−R+nc_H)` at tested points, per-point only, not uniform
positivity. If uniform R_full≥c_H n or R_rep≥c_H n proved ⇒ H−L≥c_H n ⇒
TRMI(c_H/lnθ)>0 ⇒ conditional Θ<θ via Phase-7 (β≈.02258). All conditional/
unproved; no unconditional Theta bound.

w5 PTC harness **PASS 4/4** corrected c_H-only audit: independent backward
A/B potentials on 8 n3 candidates+H×H n6, residual `|TV−ρ³V|<1e−9`; H/H×H
roots1; Hdef `.9181726389`; other n3 roots<1; HiGHS LP H/Hdef roots
`.9999999999999999/.9181726388755288` match harmonic <1e−7; corrected mixture
R_full `.403201620267`, rootB `.786078`, rootA `.711868`; w2 double-p_y
artifact reproduced; no negative R_full after correction; A/B coincide at
H/Hdef/H×H/p1³ but differ p1⊗p2 `.45855807/.46591458`, S62,S65,p*. w2 docs
present corrected. Global certification unchanged: K1 n=2 `.092765173` gap
`.000491897` (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH
out of scope.
