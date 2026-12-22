# PHASE 27 RESULTS — Pod E: lead n6 hitting-plane crystal verified (R_full<0); K* refutes R_J positivity on u1 face P6; R2/Rphi still positive

**Program:** Shannon C7 first-principles program · **Phase:** 27 (goal round 26)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-149`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline

1. **Lead wildcard n=6 hitting-plane crystal VERIFIED exactly** (w1/w2/w5).
   `K` coordinate functionals `(1,5),(1,3),(2,2),(4,1),(6,5),(4,6)`:
   `K={ (a+5b,a+3b,2a+2b,4a+b,6a+5b,4a+6b)}`,
   basis `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`. `K` size49, every nonzero k
   has some coordinate in `{3,4}`; `K∩D6={0}`; `K⊥` size2401; `p=uniform on
   K⊥` has Fourier support exactly `K⊂A6`, `W^{⊗6}p=θ^{-6}1` (max residual
   7.59e−19), energy θ^{-6}, KKT equality all states ⇒ exact u1 minimizer.
   Values match lead exactly: `E[a]=2.01228718899063`, target
   `=1.18496067764987`, `C_full=.326405868418297`,
   **`R_full=−.065347000818783<0`**, **`R_J=.105648766899351`**,
   `R2=.190253473025412`, `R_phi=.328820050558503`, `EH=1.77302994839`,
   `Ephi=1.51378072821`; actual **`H−L=ln2401−6lnθ=.588069270740073`**
   (`2401=7^4`, so ln2401=4ln7; note earlier brief typo 4.47989 corrected).
   `EC levels=[.494144,.826585,.728297,.924795,1,1]`; `Ephi=[.725260,
   .253585,.428182,.106754,0,0]`; last two levels deterministic; Hcube size13.
2. **R_J positivity REFUTED on the u1 face P6 by another hitting plane K***
   (w2, independently scripted): basis `v1=(4,2,1,4,3,0)`,
   `v2=(4,3,1,1,0,2)`; all 48 nonzero k have some coordinate in `{3,4}`;
   `K∩{0,±1,±2}^6={0}`; `K⊥` size2401; `p=uniform K⊥∈P6` global u1
   minimizer. Exact values: `E[a]=1.7703915576`, `Λ=.2950652596`, target
   `=1.0425173858`, `C_full=.33598508936`, `R_full=+.04817111108`,
   `EC=[.7346970641,.7376848874,.6928428331,.9582643319,1,1]`,
   **`R_J=−.02039811996<0`**, `R2=+.03074710797`, `R_phi=.32819457847`.
   Actual `H−L=.5880692707>0`. **`R_J≤R2` still holds; R2/Rphi positive.**
   This refutes positivity of the R_J relaxation on P6, **not** H−L/TRMI.
3. **n6 hitting-plane scan (w2):** 647 distinct hitting 2D subspaces (64
   direct sums+lead K+582 random; GL2 RREF representatives, not signed-perm
   orbit-quotiented): **96 have R_full<0**; min R_full lead K `−.065347`
   (no further negative); **min R_J `−.02039811996` at K***; min R2
   `+.02195543223`; min R_phi `+.29684740434`; **no R2/Rphi≤0**. Scan
   nonexhaustive.
4. **n9 limited scan (w4):** line/K6-product constructions: n9 line+K6
   `R_full=.01590421`; n9 other lines `R_full=.24375363`; corresponding
   minima (R_J) `.186899978` and `.243753633`; all positive in tested n9
   constructions; no n9 negative found; full 3D hitting-plane sweep not
   completed. n6 lead K R_full `−.065347`; n3 lines R_Full `.0812512`.
5. **Obstruction/meaning:** negative `R_full` or `R_J` at a global minimizer
   only kills that valid lower-bound relaxation; actual `H−L=.58806927>0`.
   R2/Rphi remain positive on all tested points, including lead K and K*;
   no R2/Rphi≤0 found. Faces P6 contain such crystals, so any all-n proof
   must target R2/Rphi/true gap, not R_J/R_full positivity. R_J≤R2 preserved.
   No invalid support-E L used; no unconditional Theta bound.

## 1. Status / audit

w1 exact enumeration/K⊥/P6 membership/values; w2 K*/647-subspace scan and
independent script; w3 theory/bounds; w4 n9 limited scan; w5 PTC audit
updated for K*. Root records w3/w4/w5 docs status in ROSTER. If uniform
R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via
Phase-7; no proof/unconditional Theta claim. Global certification unchanged:
K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
Corridor unchanged; EOH out of scope.
