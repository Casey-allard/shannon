# PHASE15_VERIFICATION — Pod V independent audit (Phase 15 / goal round 14)

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 15 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-116` (`solve-p15-v`)
**Date:** 2026-12-21. All Phase-15 Pod V writes under `runs/phase15/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof of Shannon capacity of C7 exist in Phase-15 material? NO.** Certified corridor unchanged:
`3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.

- **MAJOR AUDIT RESULT: Pod E's proposed support-size bound `H(Y|X) >= E[L(a)]`, `L(a)=log C(n,a)+a ln2`, is REFUTED (direction error).** Correct: for fixed (X,a), Y lies in at most `C(n,a)2^a` states, so `H(Y|X,a) <= E[L(a)]` (uniform on shell maximizes entropy) — an **upper bound**. The chain `H(Y|X)=H(Y|X,a)+H(a|X) >= H(Y|X,a)` cannot yield `H(Y|X) >= E[L(a)]`.
  - **Synthetic general counterexample:** X constant, n=3, a uniform on {0,1,2}, Y deterministic distinct given a: `H(Y|X)=ln3=1.098612289`; L0=0,L1=ln6=1.791759469,L2=ln12=2.484906650; `E[L]=(0+ln6+ln12)/3=1.425555373 > H` by +.326943084; H(Y|X,a)=0≤EL.
  - **Exact global u1 minimizer counterexample H×H n=6** (product of two global H minimizers is global at u1): H block q_a `{0:.7452506789629328,3:.2547493210370672}`; H×H convolution `{0:.5553985744947124,3:.37970420893644097,6:.06489721656884674}`; μ=1.5284959262224, Λ=.254749321037; L0=0,L3=ln20+3ln2=5.075174,L6=6ln2=4.158883; **E[L]=2.196964794873605**; **H(Y|X)=2·.7440716823761693=1.4881433647523385**; **EH−EL=−.708821430121<0**; E[L−H]=+.708821430121. Actual gap `H−L=2·.2940346353704526=.5880692707409052`; target `μln(1/u1)=.9000740940`; **Sgap=EL−target=1.2968907009 > actual gap .588069271 by +.7088214301**. Thus **both `H(Y|X)≥EL` and `H−L≥Sgap` are FALSE at an exact global minimizer.**
  - `Sgap≥κμ`, κ=ln2−ln(1/u1)=ln(2u1)=`.104284574798`, is valid algebra about the heuristic Sgap only (L(a)≥a ln2, equality a∈{0,n}, s=u1); it does not transfer to H−L. Any TRMI/Θ chain via Sgap is broken.
- **Sgap numeric diagnostics remain positive at tested q points** (EH≥EL happens numerically there): min p1 n1 u1 **+.0244143935** (EL=.1622748911, μ=Λ=.2341131806, target=.1378604976; a-dist {.7658868194,.2341131806}); BranchA s=.6 +.04192639; uniform n1/n2/n3 +.0548586442/+.4553503134/+.9862990081; H u1 +.0796992739 (EL=.5297363209, μ=.7642479631, Λ=.2547493210, target=.4500370470, EH=.7440716824); Hdef s=.6 +.1650061017; S20 s=.6 +.18884449; p2 +.1938273555; p1² +.2973971874; p1³ +.6642005707; p1⊗p2 +.5569739992; S62 +.34361177; S65-original +.35872441 (w4 S65-search stale .35282904 wrong weights); p* +.38322823; H×H +1.2968907009. w2 80 points any_Sgap≤0 False; w4 23 rows positive; w1 28 rows. **No negative Sgap; empirical only, no proof.**
- **No uniform Λ_n≥Λ0>0 proved.** Known min Λ=p* n3 s=.6 `.129620369` (μ=.3888611069); next n2 S20 s=.6 .1499043771, S62 .1682364756, S65 .17519844, p2² .1940341058, p1 .2341131806, H .2547493210, Hdef .3016759777, uniform .5260475418; u1-face min per n: n1 p1 .234113, n2 p2 .194034, n3 p1⊗p2 .207394, n4 p2² .194034; s=1 codes Λ=0 global outside window; no face Λ→0; KKT/energy/qx/PZ/reverse envelope gave none. Even a Λ lower bound cannot repair invalid EL→H(Y|X) step.
- **Pod E root corrected17:34:49:** PHASE15_RESULTS headline "support-size step NOT a lower bound/INVALID"; labels Sgap empirical diagnostic; retracts all bound wording; BLOCKER/LEDGER/POD_REPORT updated. Stale pre-audit PHASE15_BRIEF, earlier w1 README ("support bound proof verified"), w4 README (H−L≥Sgap), w5 PTC early `support_bound_holds=True` sections superseded/not to cite; w1 final submission updated17:35:50 withdraws stale proof wording. w5 PTC report mentions p1^4 alongside H×H but its violations list only HxH; w2 flags p1^4 mention typo/inconsistency (p1^4 EL1.63245<HYX1.86495 passes); H×H decisive. Pod E w3 reported nonstationary n2 p EH=.4265532653<EL=.4339398422 (not independently verified by w5; w3 submission; consistent with direction error; actual global H×H decisive).
- **R_phi/R2 remain VALID lower bounds (φ minimum entropy on collision shell, not shell max), positive at all tested but UNPROVED uniformly.** `R_phi(H×H)=+.304981326>0`, actual gap .588069271>0: support counterexample does NOT refute R_phi. Min R_phi=+.15249066 at H n3 u1 (c=.05083022); R2 min +.08125121 (c2=.02708374) but unproved; 1−C bound fails H R1=−.03788423; per-coordinate deterministic levels i=2,3 at H. No Rφ≤0/R2≤0/true-gap counterexample. No all-n proof; no TRMI/Θ promotion.
- **Carried unchanged:** m4 Q_H² product225 best/no code≥226/α(G²)∈[225,299] open; α(Q_H²)=21 old Q3 exact finite; m4 phase13 alpha valid; α(C7⁴)=108 NOT exact/never upper (authority108≤α≤112,Lean114); Phase12 B&B LB1/16 invalid true0; Phase11 rational lower m2≥.0908519569864053 valid weak; n2 global OPEN; K1 gaps; H3 route dead; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weak TRMI/collision/PZ open/unrefuted. **No θ-tightness/Θ(C7) bound; NO complete proof.**

**Ledger: 25 entries, 0 solution claims** = 6 lead-curated + w2 6 + w3 4 + w4 5 + w5 4 (w1 audits in `P15-W1-REPRO`). Classes `REFUTED=9`, `VALID_FRAGMENT=9`, `OPEN=2`, `PRIOR_ART=4`, `OVERCLAIM=1`. w2 final submission (6 entries) arrived17:37 and is integrated.

---

## 1. Timeline of correction

- Pod E initial root/brief claimed `H(Y|X)≥H(Y|X,a)≥E[L(a)]` and hence `H−L≥Sgap`; w1/w2/w4/w5 independent audits found direction error; w1 then found exact global H×H n=6 counterexample; w5 independently reported `support_bound_violations ['HxH_n6_u1']` and general synthetic; w2 verified H×H and synthetic; w4 verified synthetic+H×H and noted root corrected; w3 verified H×H and stale docs.
- Root Pod E corrected PHASE15_RESULTS at17:34:49 and BLOCKER/LEDGER/POD_REPORT; final root no longer claims Sgap is a bound. Valid remaining: R_phi/R2 positive tested unproved; no uniform Λ; no certified counterexample; no Θ proof. Stale worker docs listed in corrections/not to cite.

---

## 2. Corrections / hygiene

1. Support-size bound REFUTED; Sgap empirical only; Sgap≥κμ algebra heuristic only; root corrected. Do not cite initial PHASE15_RESULTS/BRIEF, earlier w1 README, w4 README, or w5 PTC early support_bound_holds sections as proof.
2. Sgap numeric values positive diagnostics; w4 S65-search stale weights .35282904 vs S65-original .35872441 (root distinguishes; min p1 unaffected).
3. No uniform Λ lower bound; known min Λ=.129620369 at p* n3 s=.6; s=1 codes Λ=0 outside window; no face Λ→0.
4. R_phi/R2 valid genuine lower bounds positive tested unproved; H×H does not refute Rphi; R1=1−C fails H −.03788423; per-coordinate obstruction carried.
5. Carried α(Q_H²)=21; m4 alpha valid; m4 Q_H² product225/no≥226/α∈[225,299] open; α(C7⁴)=108 NOT exact/never upper; Phase12 B&B true LB0; Phase11 rational lower valid weak; n2 global OPEN; K1 gaps; θ(Q) open; theta-tightness OPEN; no Θ(C7) bound.
6. Phase15 dirs only Pod E/V; no Pod S/L/A/T phase15; no new m4 Q_H² claims. Pod V w1/w3/w4/w5 submissions present; w2 submission absent at final build (covered via messages/w1/w3/w4/w5). No Pod V pycache. **NO complete proof.**

---

## 3. Worker inventory (Phase 15)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 99 files README/submission/scripts/outputs; manifest sha256 `7b85953f…` 95 files; ALL_PHASE15_SELFTESTS_PASSED, PHASE15_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Support bound refuted synthetic+exact global H×H; Sgap empirical; Rphi/R2 carried unproved; root corrected; no proof |
| **c7-v-w2** | submission absent at final build; scripts/outputs present | Independently confirmed invalid direction, synthetic+H×H counterexamples, root recheck, 80-point diagnostics; no proof |
| **c7-v-w3** | 4 candidates, README/submission/scripts/outputs | H×H global counterexample; Sgap diagnostics only; Rphi/R2 valid unproved; Pod S/L absent; no proof |
| **c7-v-w4** | 5 candidates, README/submission/scripts/outputs | Independent synthetic+H×H counterexample; root corrected/stale docs flagged; diagnostics only; no proof |
| **c7-v-w5** | 4 candidates, README/submission/scripts/outputs | Independent support-bound counterexample checks; Sgap/κμ/Λ diagnostics; Rphi/R2 carried; prior art/hygiene; no proof |

all five worker submissions integrated (w2 final6 entries arrived17:37); w1 final updated17:35:50; root corrected17:34:49. No Pod V `__pycache__`/`.pyc` remained.
