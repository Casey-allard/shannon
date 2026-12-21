# c7-v-w4 — Phase-15 independent audit: support-size bound refuted; root correction/stale docs; Rphi/Q_H² carried status

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-116`
**Window:** 2026-12-21 17:32–17:37 EST. Write scope: `runs/phase15/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 5 candidates (`V15-01..V15-04`, `ALL15-01`).

## 0. FINAL ANSWER

**No complete proof of Θ(C7) exists in the audited Phase-15 material.** The new **support-size bound `H(Y|X)≥E[L(a)]` is REFUTED** (direction error). Pod E’s final root already retracts it; stale brief/worker docs must be ignored. Valid Phase-14 `Rphi`/`R2` remain positive at tested points but **unproved uniformly**; no certified counterexample. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`. No Pod S/L/A phase15 dirs; only Pod E/Pod V; no new Q_H² claims. `α(C7⁴)=108` never used as upper.

### V15-01 — support-size bound REFUTED (independently verified)
Proposed: `H(Y|X)≥E[L(a)]`, `L(a)=ln C(n,a)+a ln2`, `a=a(x,Y)`.
- **Direction error:** `H(Y|X)=H(Y|X,a)+H(a|X)≥H(Y|X,a)` is true, but for fixed `(X,a)` the support size `C(n,a)2^a` gives **`H(Y|X,a)≤E[L(a)]`** (uniform on support maximizes entropy)—an upper bound, not lower. Thus `H(Y|X)≥E L(a)` does **not** follow.
- **Synthetic counterexample (n=3):** `X` constant, `a` uniform on `{0,1,2}`, `Y` deterministic distinct by `a`: `E L=(0+ln6+ln12)/3=1.425555373 > H(Y|X)=ln3=1.098612289`; gap `.326943084`; `H(Y|X,a)=0`.
- **Stronger actual global-minimizer counterexample:** `H⊗H` at `n=6,u1` (product of global H minimizers ⇒ global at u1); `a` distribution `{0:.5553985745, 3:.3797042089, 6:.0648972166}`; **`E L=2.1969647949 > H(Y|X)=2×.7440716824=1.4881433648`**; excess `.7088214301`. `Sgap=E L−μln(1/s)=1.2968907009` is **NOT** a lower bound on actual gap `H−L=.5880692707`.
- Hence **Sgap is empirical diagnostic only**, not a bound; `Sgap≥κμ` algebra (`κ=ln(2u1)=.1042845748`) is valid only for that heuristic quantity; equality `a∈{0,n}`, `s=u1`. My `audit_support_bound.out` independently verifies synthetic and HxH values; Pod V w1/w2/w5 agree.

### V15-02 — root correction vs stale docs
- **Pod E final root corrected:** `PHASE15_RESULTS.md/json` (17:34:49) headlines support-size step **INVALID**, says Sgap empirical only and all Phase-15 “Sgap is lower bound” wording retracted; valid remaining only Phase-14 `Rphi`/`R2` positive tested unproved; no uniform Λ bound; no certified counterexample; no Θ. **No remaining root overclaim.**
- **Stale docs still assert invalid proof:** `PHASE15_BRIEF` (pre-audit), w1 README (“support bound proof verified”, `H−L≥Sgap`), w4 README (`H−L≥Sgap`), w5 report early sections label `support_bound_holds=True/EL<=HY` for many (later HxH violation). These must not be cited; root/JSON supersede. Ledger should record correction.
- Pod V w1 weak-TRMI linear-K/conditional audits reproduce prior Phase7/13 results only (`k/n≤1/3`, `R≥.081726557>1/16`, conditional β bounds); no new proof/counterexample. No non-Pod-E research pods; no new Q_H² claims.

### V15-03 — empirical Sgap/Λ diagnostics only (NOT bounds)
All tested Sgap positive: min `p1 n1 u1 +.0244143935` (EL `.16227489`, μ=Λ `.23411318`, target `.13786050`); BranchA s=.6 `+.04192639`; uniform n1 `+.05485864`; H u1 `+.07969927`; Hdef s=.6 `+.16500610`; n2 S20 `+.18884449`; p2 `+.19382736`; S62 `+.34361177`; S65-original `+.35872441`; p* `+.38322823`; uniform n2/n3 `+.45535031/.98629901`. w2 80/w4 23/w1 27 rows all positive. κ algebra valid only for heuristic. Known min Λ `.129620369` at p* n3 s=.6; next S20 `.149904`, S62 `.168236`, S65 `.175198`; **no uniform Λ0>0 proved**; s=1 codes Λ=0 global outside window. Sgap not usable as lower bound; no proof.

### V15-04 / carried Q_H²
No Pod S/L/A phase15 directories; only Pod E/Pod V present. No new Q_H² code claims phase15; phase-14 status carried: G=(1,1,2,3), α(G)=15 exact, product225 zero-conflict best verified, lift11025, no code≥226 found, **α(G²)∈[225,299] open**, θ′ no improvement over299, no theta-tightness. Valid Phase-14 Rphi/R2 positive tested unproved; no uniform proof/counterexample. `α(C7⁴)=108` never upper (only `108≤α≤112`).

### Verdict table
| id | object | verdict |
|---|---|---|
| V15-01 | support-size bound H(Y|X)≥E L(a) | **REFUTED** (synthetic + actual HxH global minimizer); Sgap empirical only |
| V15-02 | root correction/stale docs/Pod V audits | **VALID CORRECTION in final root**; stale brief/w1/w4/w5 overclaims flagged; no new proof/Q_H²/Θ |
| V15-03 | empirical Sgap/Λ diagnostics | **VALID DIAGNOSTICS ONLY, NOT BOUNDS**; min Sgap .024414, min Λ .129620; no uniform Λ proof |
| V15-04 | Pod V prior audits / carried Q_H² | **PRIOR_ART/VALID**; no non-Pod-E research pods; Q_H² open as phase14; no Θ |
| ALL15-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); support-size route REFUTED; Rphi/R2 unproved; no Θ bound** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| support-size bound counterexamples | PASS: synthetic E L `1.425555373 > ln3 1.098612289`; HxH global E L `2.196964795 > H(Y|X) 1.488143365` (excess `.708821430`); Sgap `1.296890701` > actual gap `.588069271` (not lower bound) | `outputs/audit_support_bound.out` |

## 2. Audit conclusions
1. **Support-size proof invalid**; explicit general and actual global-minimizer counterexamples. Final Pod E root retracts correctly; stale worker/brief docs still contain overclaim and must be ignored/ledger-corrected.
2. **Sgap/κμ/Λ values are diagnostics only**; no lower bound on `H(Y|X)`; no uniform Λ lower bound.
3. **Valid Rphi/R2 remain positive tested/unproved; no counterexample.** No complete Θ proof; no new Q_H² code>225; corridor/H3 unchanged.
4. `α(C7⁴)=108` never upper; no finite-only Θ claim.

## 3. Coverage
Polled phase15 dirs 17:32–17:37 EST. Pods present: Pod E (root/brief/workers) and Pod V (lead/w1–w5); no Pod S/L/A. Read Pod V w1 support-bound/weak-TRMI audits, w2 counterexample, w5 support probe, Pod E root correction and stale docs. Anything later not audited.
