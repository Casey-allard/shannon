# POD E REPORT — Phase 15 (goal round 14): support-size lower-bound step INVALID; no uniform proof

**Program:** Shannon C7 first-principles program · **Phase:** 15 (goal round 14)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-115`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. CORRECTION — support-size step is not a lower bound

Pod V audit showed the proposed `H(Y|X)>=E[L(a)]`,
`L(a)=log C(n,a)+a ln2`, is **INVALID**: `H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a)`
holds, but support size `C(n,a)2^a` gives the **UPPER** bound
`H(Y|X,a)<=E[L(a)]`. Counterexample: `X` constant, `a` uniform on `{0,1,2}`,
Y deterministic given a: `H(Y|X)=ln3=1.0986 < E L(a)=1.4256`. Hence
`Sgap=E[L(a)]−μln(1/s)` is an **empirical diagnostic only, not a lower bound**;
all Phase-15 wording treating Sgap/κμ as a bound or proof route is **retracted**.
`κ=ln2−ln(1/u1)=ln(2u1)=.1042845748` is only heuristic algebra.

## 2. Empirical diagnostics (positive at tested points; NOT bounds)

Minimum Sgap p1 n1 u1 `.0244143935` (E L=.16227489, μ=Λ=.23411318,
target=.13786050; a-dist {0:.765887,1:.234113}); BranchA s=.6 `.04192639`;
uniform n1 `.05485864`; H u1 `.07969927` (E L=.52973632, μ=.76424796,
Λ=.25474932, target=.45003705); Hdef `.16500610`; n2 S20 `.18884449`; p2
`.19382736`; S62 `.34361177`; S65-original `.35872441` (S65-search `.35282904`);
p* `.38322823`; uniform n2/n3 `.45535031/.98629901`. w2 80/w4 23/w1 27 points
empirically positive; no negative found; nothing follows as a lower bound.

Empirical Λ: min known p* n3 s=.6 `.129620369`; next n2 S20 `.14990438`, S62
`.16823648`, S65 `.17519844`, p2² `.19403411`, p1 `.234113`, H `.254749`,
Hdef `.301676`, uniform `.526048`. u1-face sampled min per n
`.234113/.194034/.207394/.194034`; no Λ→0 found. **No lower bound Λ≥Λ0>0
proved**; s=1 codes have Λ=0 and are global there; any bound needs
window/global minimality/non-crystallinity (not obtained). Even a uniform Λ
bound would only make the heuristic uniform, not fix the invalid Sgap step.

## 3. Valid bounds remain unproved; no counterexample

Phase-14 lower bounds are valid: chain rule `H(Y|X)=Σ_i E H(q_i)` exact;
`H(q_i)>=φ(C_i)` ⇒ `H−L>=R_phi=Σ_i Eφ(C_i)−nΛln(1/s)` valid; R2 via
`φ>=-lnC` valid. Both positive at all tested points (Rphi min +.15249066 at
H u1; R2 min +.08125121 at H u1; tensor additivity verified) but **no uniform
proof obtained**. This phase produced no valid new lower bound on H(Y|X)/Rphi:
the support-size attempt failed by direction error; `H(Y|X,a)<=E L(a)` is an
upper bound, not useful for lower bounding H(Y|X). No certified-global
counterexample found. No weak-TRMI proof; no solution.

## 4. Missing lemma / audit

**Prove `R_phi>=c n>0` (or `R2>=c n>0`, or any `H−L>=c n`) for all window global
minimizers; or find certified-global counterexample.** Support-size heuristic is
dead as a proof route; empirical tables diagnostics only. Pod V audit caught the
direction error; root docs corrected. w3 docs present and corrected (independently confirmed support-size step invalid; random nonstationary n2 counterexample H(Y|X)=.426553<E L=.433940); w5 docs present PASS 6/6. Global certification unchanged: K1 n=2
`.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN. Corridor
unchanged; no unconditional Theta claim; EOH out of scope.
