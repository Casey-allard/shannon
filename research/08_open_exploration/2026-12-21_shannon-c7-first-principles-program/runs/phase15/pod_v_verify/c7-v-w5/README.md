# c7-v-w5 (Phase 15) — support-size Sgap REFUTED as lower bound; valid Rφ/R2 carried unproved; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (4 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/{support_bound_counterexample_check.txt,support_bound_probe.txt,prior_art_phase15.txt}`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line — Phase15 support-size derivation INVALID/OVERCLAIM

- Claimed `H(Y|X)≥H(Y|X,a)≥E[L(a)]`, `L(a)=log C(n,a)+a ln2`. **Direction
  wrong:** for fixed `(X,a)`, support size is `C(n,a)2^a`; uniform maximizes
  entropy, so **`H(Y|X,a)≤E L(a)` is an UPPER bound**, not lower.
  `H(Y|X)≥H(Y|X,a)` cannot yield `≥EL`.
- **General counterexample** (verified independently, `outputs/
  support_bound_counterexample_check.txt`): n=3, X constant, a uniform
  {0,1,2}, Y deterministic distinct given a. `H(Y|X)=ln3=1.0986122887`;
  L0=0,L1=ln6=1.7917594692,L2=ln12=2.4849066498; `E L=1.4255553730`
  **> H by +.3269430843**. Conditional entropy given a is0≤EL.
- **Actual q counterexample:** H×H n6 u1 (Phase14 tested candidate) has
  q_a={0:.5553985745,3:.3797042089,6:.0648972166}; `EL=2.1969647949`;
  `EH=H(Y|X)=1.4881433648 < EL`; target .9000740940; actual gap
  **H−L=.5880692707**; `Sgap=EL−target=1.2968907009 > gap by+.7088214301`.
  So both `H(Y|X)≥EL` and `H−L≥Sgap` are FALSE even at an actual tested q.
  Pod V w1 audit `support_bound_phase15_audit.txt` found this; my independent
  calculation matches to ~1e−15. Sgap is **not a lower bound** on H−L/EH.
- Pod E root initially claimed support-size bound/derivation; corrected at
  17:34:49 to **empirical diagnostic only / retract all bound wording**.
  My urgent message to lead confirms. Any earlier "Sgap bound"/"via Sgap
  TRMI" claim is OVERCLAIM and must be retracted.
- Sgap numeric values remain positive at tested points (empirical only):
  w1 28 rows min **p1 n1 u1 +.0244143935** (EL .1622748911,μ=Λ .2341131806,
  target .1378604976; a-dist{.7658868194,.2341131806});
  BranchA s=.6+.04192639; uniform n1+.05485864; H u1+.07969927
  (EL.5297363209,μ.7642479631,Λ.2547493210,target.4500370470,EH.7440716824);
  Hdef s=.6+.16500610; S20 s=.6+.18884449; p2+.19382736; S62+.34361177;
  S65-original+.35872441; p*+.38322823; uniform n2/n3+.45535031/.98629901.
  w2 80 points any_Sgap_le0 False, min p1; w4 23 rows all positive.
  `Sgap≥κμ`, κ=ln2−ln(1/u1)=ln(2u1)=.1042845748, is valid algebra for the
  heuristic quantity only (L(a)≥a ln2; equality a∈{0,n}), gives no EH/gap.
- **Min known Λ** p* n3 s=.6 **.129620369** (μ .3888611069); next n2 S20
  s=.6 .1499043771; S62 .1682364756; S65 .17519844; p2² .1940341058; p1
  .2341131806; H .2547493210; Hdef .3016759777; uniform .5260475418.
  u1-face min per n: n1 .234113(p1), n2 .194034(p2), n3 .207394(p1⊗p2),
  n4 .194034(p2²); **no face point Λ→0 or uniform Λ≥Λ0 proof**; at s=1
  codes can μ=0 (e.g. {0,2,4} coordinate codes avoid ±1 differences).
  Even if heuristic were a bound, positive c needs Λ≥Λ0>0 unproved.

## 1. Valid entropy bounds carried (not refuted)

- `Rφ=Σ_i Eφ(C_i)−nΛln(1/s)` and `R2=Σ_i E[−ln C_i]−target` remain
  **valid lower bounds**: φ(C) is the minimum Shannon entropy over all
  7-symbol distributions with collision C, so `H(q_i)≥φ(C_i)` by definition
  (unlike support-size EL which is max entropy). Phase14: Rφ min
  **+.15249066** H n3 u1; R2 min **+.08125121** H u1; all tested positive
  (76+21 points), Rφ additive products H×H+.30498133 etc. `φ≥1−C` too weak
  at H (Σ(1−EC)=.412153<target.450037 ⇒ −.037884); Rényi2 passes unproved.
- No `Rφ≤0`/R2≤0/true gap counterexample found; uniform `c>0` unproved; no
  TRMI/all-n proof; true entropy gap open.
- **Carried alpha:** α(C7⁴) authority ONLY `108≤α≤112` (Lean114); never108
  upper. α(Q_H²)=21 exact finite Phase9; m4 exact state1123=15,1112=15,
  1113=15,0123=14,1122=14,0113=14,0012=10; 0112∈{14,15}. θ(Q),θ-tightness,
  Θ(C7) open; no Pod T; corridor unchanged.

## 2. Hygiene / poll

Pod E root updated17:34:49 retracted initial support-bound claim; w1 audit
found invalid direction & H×H violation; Pod V w2 general counterexample
`172_support_bound_counterexample.txt`; my independent script confirms both.
w4 `S65-search` stale wrong weights .35282904 vs `S65-original` .35872441;
root distinguishes/use original; min p1 unaffected. Phase15 dirs only
`pod_e_entropy`, `pod_v_verify` at poll; no Pod S/A/T dirs; Pod E root
present; Pod E w3 files absent at poll (see root note); no pycache from me.
**No complete proof; support-size route dead as bound; no corridor movement.**
