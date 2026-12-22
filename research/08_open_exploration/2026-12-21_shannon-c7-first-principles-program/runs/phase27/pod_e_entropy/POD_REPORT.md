# POD E REPORT — Phase 27 (goal round 26): lead n6 hitting crystal verified R_full<0; K* refutes R_J positivity on u1 P6; R2/Rphi still positive

**Program:** Shannon C7 first-principles program · **Phase:** 27 (goal round 26)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-149`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Lead K n6 hitting-plane crystal verified exactly

`K` coordinate functionals `(1,5),(1,3),(2,2),(4,1),(6,5),(4,6)`:
basis `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`; `K` size49; every nonzero k has
some coordinate in `{3,4}` (hit counts 1:24,2:16,3:4,4:4); `K∩D6={0}`; `K⊥`
size2401; `p=uniform K⊥` has Fourier support exactly `K⊂A6`,
`W^{⊗6}p=θ^{-6}1` residual 7.59e−19, energy θ^{-6}, KKT equality all states
⇒ exact u1 global minimizer. Values match lead: `E[a]=2.01228718899063`,
target `=1.18496067764987`, `C_full=.326405868418297`,
**`R_full=−.065347000818783<0`**, `R_J=.105648766899351`,
`R2=.190253473025412`, `R_phi=.328820050558503`, `EH=1.77302994839`,
`Ephi=1.51378072821`; actual `H−L=ln2401−6lnθ=.588069270740073`
(`2401=7^4`, so 4ln7−6lnθ; brief typo 4.47989=6ln(1+2u) is not H−L,
flagged by w1/w3/w4/w5). EC levels `[.494144,.826585,.728297,.924795,1,1]`;
Ephi `[.725260,.253585,.428182,.106754,0,0]`; last two levels deterministic;
Hcube size13. Only R_full negative here; R_J/R2/Rphi/H−L positive.

## 2. K* refutes R_J positivity on u1 face P6 (w2; w5 independently verifies)

Basis `v1=(4,2,1,4,3,0)`, `v2=(4,3,1,1,0,2)`: all48 nonzero k have some coord
`{3,4}`; `K∩D6={0}`; K⊥ size2401; uniform `p∈P6` exact u1 global minimizer.
Values (w2/w5): `E[a]=1.7703915576`, `Λ=.2950652596`, target
`=1.0425173858`, `C_full=.33598508936`, `R_full=+.04817111108`, EC
`[.7346970641,.7376848874,.6928428331,.9582643319,1,1]`,
**`R_J=−.02039811996<0`**, `R2=+.03074710797`, `R_phi=.32819457847`,
actual `H−L=.5880692707>0`. **R_J≤R2 still holds; R2/Rphi positive.**
This refutes positivity of the R_J relaxation on P6, **not** H−L/TRMI.

## 3. Scans

w2 n6 scan 647 distinct hitting 2D subspaces (64 direct sums+lead K+582
random; GL2 RREF reps, not signed-perm orbit-quotiented): **96 R_full<0**;
min R_full lead K `−.065347`; **min R_J `−.02039811996` at K***; min R2
`+.02195543223`; min R_phi `+.29684740434`; **no R2/Rphi≤0**. Nonexhaustive.

w4 n9 limited 13 constructions: 8 n3 lines each R_full `.0812512111`;
`K6⊕line` 8 variants K⊥117649, mθ^-9, E[a]=2.7765351521, C_full=.1918767702,
R_full=+.0159042103, additive R_J=.1868999781, R2=.2715046841, R_phi
=.4813106630; `line³` 5 combos E[a]=2.292743889, C_full=.203139010,
R_full=+.24375363, additive R_J=R2=.24375363, R_phi=.45747199. All positive;
no n9 negative in 13 constructions; not exhaustive 3D hitting-plane search.

## 4. Meaning / missing / audit

Negative `R_full` or `R_J` at a global minimizer kills only that valid
lower-bound relaxation; actual `H−L=.58806927>0`. R2/Rphi positive on all
tested incl K,K*; no R2/Rphi≤0 found. Faces P6 contain these crystals, so
all-n proof must target R2/Rphi/true gap, not R_J/R_full positivity. R_J≤R2
preserved. Missing: `R2≥c n` or `R_phi≥c n` or true H−L gap; or R2/Rphi≤0
hitting crystal. No invalid support-E L used; no unconditional Theta bound.

w1 exact K/K⊥/P6 values; w2 K*/647 scan + independent script; w3 theory/K*
values; w4 n9 limited; w5 PTC report **PASS 5/5** and independently verified
K* (R_J=−.020398119960<0, R2=.030747107974>0, Rphi=.328194578472>0,
Rfull=.048171111078>0, H−L=.58806927074). w1–w5 docs present. If uniform
R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via
Phase-7. Global certification unchanged: K1 n=2 `.092765173` gap
`.000491897` (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged;
EOH out of scope.
