# PHASE 15 RESULTS — Pod E: support-size heuristic EMPIRICAL ONLY (direction corrected); no uniform proof

**Program:** Shannon C7 first-principles program · **Phase:** 15 (goal round 14)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-115`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; finite/lab values
are not bounds unless marked proved.

## 0. CORRECTION (Pod V audit) — support-size step is NOT a lower bound

The proposed support-size derivation `H(Y|X)>=E[L(a)]`,
`L(a)=log C(n,a)+a ln2`, is **INVALID**. `H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a)` is
fine, but for fixed `(X,a)` the support has size `C(n,a)2^a` gives an **UPPER**
bound `H(Y|X,a)<=E[L(a)]` (uniform on support maximizes entropy), not a lower
bound on `H(Y|X)`. Explicit Pod V counterexample: `X` constant, `a` uniform on
`{0,1,2}`, Y deterministic given a: `H(Y|X)=ln3=1.0986 < E L=1.4256`. Hence
`Sgap:=E[L(a)]−μln(1/s)` is an **empirical diagnostic only, not a lower bound**
on `H−L`; `H−L>=Sgap`, `Sgap>=κμ` describe the heuristic quantities and do NOT
prove anything about `H(Y|X)`. **Retract all Phase-15 wording that Sgap is a
bound or that uniform Sgap/Lambda would prove TRMI via this bound.** Values
below are recorded only as empirical diagnostics.

## 1. Empirical Sgap values (all positive at tested points; NOT bounds)

Computing `Sgap=E[log C(n,a)+a ln2]−μln(1/s)` on known candidates gives positive
values everywhere: minimum p1 n1 u1 `+.0244143935` (E L=.16227489,
μ=Λ=.23411318, target=.13786050; a distribution `{0:.765887,1:.234113}`);
BranchA s=.6 `+.04192639`; uniform n1 `+.05485864`; H u1 `+.07969927`
(E L=.52973632, μ=.76424796, Λ=.25474932, target=.45003705); Hdef s=.6
`+.16500610`; n2 S20 s=.6 `+.18884449`; p2 n2 `+.19382736`; S62 `+.34361177`;
S65-original `+.35872441` (S65-search `.35282904`); p* `+.38322823`; uniform
n2/n3 `+.45535031/.98629901`. w2 80 points any_Sgap_le_0=False; w4 23 points
all positive; w1 27 rows positive. **These are lab diagnostics, not lower bounds
on H(Y|X), and provide no proof/gap.**

`L(a)≥a ln2` gives `E L≥μln2`, so the heuristic `Sgap≥μ(ln2−ln(1/s))≥κμ`,
`κ=ln2−ln(1/u1)=ln(2u1)=.1042845748`, equality iff `a∈{0,n}` a.s. and s=u1;
this algebra is correct for the heuristic quantity only.

## 2. Empirical μ/Λ values (no lower bound proved)

Minimum known `Λ_n=E_q[a]/n` is `p*` n3 s=.6 `.129620369` (μ=.3888611). Next:
n2 S20 s=.6 `.14990438`; S62 `.16823648`; S65 `.17519844`; p2² `.19403411`;
p1 `.234113`; H u1 `.254749`; Hdef s=.6 `.301676`; uniform u1 `.526048`.
u1-face sampled min Λ per n: n1 `.234113`, n2 `.194034`, n3 `.207394`
(p1⊗p2), n4 `.194034` (p2²); no face point with Λ→0 found. **No uniform
`Λ_n>=Λ0>0` is proved**; `s=1` codes have Λ=0 and are global there, so any
lower bound must use window/global minimality/non-crystallinity (none obtained).

## 3. What actually still holds (valid lower bounds from Phase 14)

The exact chain rule and sequential scalar collision bounds remain valid:
`H(Y|X)=Σ_i E H(q_i)` exactly; `H(q_i)>=φ(C_i)` (min entropy given collision
C_i) is a valid lower bound since φ is the minimum over distributions with that
collision; thus `H−L>=R_phi=Σ_i Eφ(C_i)−nΛln(1/s)` is a **valid** lower bound,
and `R2=Σ_i E[−ln C_i]−nΛln(1/s)` is valid via `φ(C)>=−lnC`. Both are positive
at all tested points (Phase 14: Rphi min +.15249066 at H u1, R2 min +.08125121
at H u1; tensor additivity verified). They remain **unproved uniformly**.
Attempts this phase to prove a valid new lower bound on `H(Y|X)`/`Rphi` via
support size failed due to the direction error; no valid replacement uniform
lower bound on `H(Y|X)` beyond the trivial `>=0` / `Rphi>=...` was obtained.
`H(Y|X,a)<=E L(a)` is an upper bound on the conditional entropy given a, not
useful for lower bounding H(Y|X) or Rphi.

## 4. Status / missing lemma / audit

**No uniform proof of any weak gap obtained; no certified-global counterexample
found.** The support-size heuristic is empirical only and retracted as a bound.
Valid unproved targets remain: `R_phi>=c n>0` (or `R2>=c n>0`), any `H−L>=c n`,
or a uniform lower bound on `Λ_n`/`μ` (which would at most make the empirical
Sgap heuristic uniform, not by itself prove H(Y|X)≥Sgap). Least falsifiers:
certified-global window minimizer with `H−L<=0`/collision failure/Rphi<=0;
none found. w2/w4/w1 empirical tables recorded as diagnostics only. w5/w3 docs
status: see member dirs (if absent, report honestly). Global certification
unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4
global OPEN. Corridor unchanged; no unconditional Theta claim; EOH out of scope.
