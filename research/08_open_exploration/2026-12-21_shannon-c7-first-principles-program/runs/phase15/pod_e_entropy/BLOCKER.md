# BLOCKER (Phase 15) — support-size lower-bound step INVALID; Rphi/R2 remain valid but unproved

**Task:** `task-115` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. CORRECTION — support-size "bound" is empirical only, not a bound

Pod V audit found the proposed step `H(Y|X)>=E[L(a)]`,
`L(a)=log C(n,a)+a ln2`, is **INVALID**. `H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a)`
is true, but for fixed `(X,a)` the support size `C(n,a)2^a` gives the **UPPER**
bound `H(Y|X,a)<=E[L(a)]` (uniform on support maximizes entropy). Counterexample:
`X` constant, `a` uniform on `{0,1,2}`, Y deterministic given a:
`H(Y|X)=ln3=1.0986 < E L(a)=1.4256`. Therefore
`Sgap:=E[L(a)]−μln(1/s)` is an **empirical diagnostic only, NOT a lower bound on
H−L or H(Y|X)**. All Phase-15 wording claiming Sgap is a bound / would prove a
positive gap is **retracted**; the algebra `Sgap>=κμ`,
`κ=ln2−ln(1/u1)=ln(2u1)=.1042845748`, equality iff a∈{0,n},s=u1, is true only
for the heuristic quantity and proves nothing about H(Y|X).

## 2. Empirical values only (all positive as diagnostics; no proof)

Sgap (empirical): p1 n1 u1 `+.0244143935` (min; E L=.16227489, μ=Λ=.23411318,
target=.13786050); BranchA s=.6 `+.04192639`; uniform n1 `+.05485864`; H u1
`+.07969927`; Hdef s=.6 `+.16500610`; n2 S20 `+.18884449`; p2 `+.19382736`;
S62 `+.34361177`; S65-original `+.35872441` (S65-search `.35282904`); p*
`+.38322823`; uniform n2/n3 `+.45535031/.98629901`. w2 80/w4 23/w1 27 points
all positive empirically; nothing follows as a lower bound.

Empirical μ/Λ: min known `Λ=p*` `.129620369`; next n2 S20 `.14990438`, S62
`.16823648`, S65 `.17519844`, p2² `.19403411`, p1 `.234113`, H u1 `.254749`,
Hdef `.301676`, uniform u1 `.526048`. u1-face sampled min Λ per n
`.234113/.194034/.207394/.194034`; no Λ→0 found. **No lower bound Λ≥Λ0>0
proved**; s=1 codes have Λ=0 and are global there, so any bound uses
window/global minimality/non-crystallinity (none obtained). Even a uniform Λ
bound would only make the empirical heuristic uniform, not fix the invalid
Sgap→H(Y|X) step.

## 3. What remains valid and open

**Valid Phase-14 lower bounds:** chain rule `H(Y|X)=Σ_i E H(q_i)` exact;
`H(q_i)>=φ(C_i)` where φ(C)=min Shannon entropy of a 7-symbol distribution
with collision C; hence **`H−L>=R_phi:=Σ_i Eφ(C_i)−nΛ_n ln(1/s)` is valid**,
and `R2=Σ_i E[−ln C_i]−nΛ ln(1/s)` valid via `φ>=-lnC`. Both positive at all
tested points (Rphi min `+.15249066` at H u1; R2 min `+.08125121` at H u1;
tensor additivity verified) but **unproved uniformly**. This phase did not
produce a valid new lower bound on H(Y|X) or Rphi: the support-size attempt
failed by direction error; `H(Y|X,a)<=E L(a)` is an upper bound and not useful
for lower bounding H(Y|X). No certified-global counterexample found.

**Missing lemma:** prove `R_phi>=c n>0` or `R2>=c n>0` (or any `H−L>=c n`) for
all window global minimizers, or find certified-global minimizer violating.
Support-size heuristic is dead as a proof route; empirical tables are
diagnostics only. w5 phase-15 audit see member README (correction noted).
Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
(.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional
Theta claim; EOH out of scope.
