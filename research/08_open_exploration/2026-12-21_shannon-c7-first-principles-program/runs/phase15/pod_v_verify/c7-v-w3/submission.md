# c7-v-w3 — Phase-15 independent adversarial audit: sequential-entropy support/simple-bound refuted; Λ lower bound unproved; m4 Q_H² carried

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-116`
**Write scope:** `runs/phase15/pod_v_verify/c7-v-w3/` only; phase0–14 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 4 candidate verdicts, 6 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 15; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** Phase-15 dirs are only `pod_e_entropy` and `pod_v_verify`; **`pod_s_spectral` and `pod_l_lower` are ABSENT**. No Pod S/L files; no phase-15 m4 Q_H² updates. Audited Pod E's sequential-entropy support/simple-bound work (the only relevant pod).
>
> ## Support-size bound is FALSE — major correction/refutation
> Proposed: `H(Y|X) ≥ E[L(a)]`, `L(a)=log C(n,a)+a ln2`, hence `Sgap:=E L(a)−μ ln(1/s)` lower-bounds the gap.
> - **Direction error:** `H(Y|X)=H(Y|X,a)+H(a|X) ≥ H(Y|X,a)` is true, but for fixed `(X,a)`, `Y` lies in at most `C(n,a)2^a` states, so **`H(Y|X,a) ≤ E[L(a)]`** (uniform on support maximizes entropy), **not ≥**.
> - **Explicit global counterexample `H⊗H` at n=6, u1:** product of two global `H` minimizers, hence global at u1. `q_a` distribution `{0:.5553985745, 3:.3797042089, 6:.0648972166}`; **`E L=2.1969647949 > H(Y|X)=1.48814336`** (excess **.70882143**); actual gap `H−L=.58806927`; **`Sgap=1.29689070 > actual gap`**, so Sgap is an empirical diagnostic, NOT a lower bound. My independent `audit_p15_support.py` matches Pod E w5.
> - Pod E **w5 harness explicitly flags** `support_bound_violations: ['HxH_n6_u1']` and states the bound false at a global minimizer; **BLOCKER.md and corrected PHASE15_RESULTS (17:35) retract all Sgap-bound wording**. Initial PHASE15_RESULTS (17:34) and w2/w4 READMEs still contain the invalid derivation—**do not cite them as proof**.
>
> ## What remains valid
> - **Sgap arithmetic/heuristic:** positive at all tested points; min `+.0244143935` p1 n1 u1; H u1 `.07969927`; Hdef s=.6 `.16500610`; p2 `.19382736`; uniform n1 `.05485864`, n2 `.45535031`, n3 `.98629901`; S62 `.34361177`, S65 `.35872441`, p* `.38322823`. Algebra **`Sgap≥κμ`** with `κ=ln(2u1)=.1042845748` is true for the heuristic, equality iff `s=u1` and `a∈{0,n}` a.s. (p1 n1, uniform n1, H u1). **But it does not bound `H(Y|X)`/gap.**
> - **Λ diagnostics:** all known values positive; min `p*` n3 s=.6 **`.129620369`**; next n2 S20 `.14990438`, S62 `.16823648`, S65 `.17519844`, p2² `.19403411`, p1 `.234113`, H u1 `.254749`, Hdef `.301676`, uniform u1 `.526048`. No Λ≤0/tiny found; no u1-face point with Λ→0; **no uniform Λ≥Λ0>0 proved**; s=1 codes have Λ=0 and are global there. Even a Λ lower bound would not repair the invalid Sgap→H(Y|X) step.
> - **R_phi / R2 remain valid candidate-level bounds but unproved:** chain rule `H(Y|X)=Σ E H(q_i)`; `H(q_i)≥φ(C_i)` gives `H−L≥R_phi:=ΣEφ(C_i)−nΛln(1/s)`; `R2:=ΣE[−ln C_i]−nΛln(1/s)` valid via `φ≥−ln C`. Phase-14 values: **R_phi min +.15249066 at H u1; R2 min +.08125121 at H u1**; all tested positive; products additive; no certified-global counterexample found. **No uniform proof.**
> - **Simple `φ(C)≥1−C` fails at H:** Σ(1−E C_i)=.412153 < target .450037 ⇒ `R_simple≈−.037884<0` despite actual gap positive; cannot prove. Per-coordinate bounds impossible (H levels 2,3 deterministic C=1,φ=0). Support-size heuristic dead as proof route.
>
> **m4 Q_H²:** no phase-15 Pod S/L updates; carry Phase-14: `G=Q_(1,1,2,3)` 343v deg80 edges13720 α=15 exact; product **225** zero conflicts; lift C7^8 size **11025**; no code ≥226 found; `θ(G²)=299.548039152⇒α≤299`; θ′=θ tight no Schrijver improvement; row-fibre LP321.5625/MILP dual320 weak; exact **α(G²)∈[225,299] OPEN**; targets226/248/260/290 open, ≥300 impossible. **α(C7^4)=108 NEVER upper (authority108≤α≤112, Lean114).**

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P15-E1 | support-size bound H(Y|X)≥E L(a); Sgap lower bound | **REFUTED/OVERCLAIM corrected.** Direction reversed (`H(Y|X,a)≤E L(a)`); global H⊗H n6 u1: E L=2.1969647949>H(Y|X)=1.48814336, Sgap1.29689070>gap.58806927. My audit + Pod E w5; root BLOCKER/corrected results retract; initial root/w2/w4 READMEs stale invalid. |
| P15-E2 | Sgap/Lambda diagnostics | **VALID DIAGNOSTICS ONLY / NOT BOUNDS.** Sgap positive all tested min .0244143935 p1; Sgap≥κμ (.1042845748) algebra true for heuristic equality cases; Λ min .129620369 p*; no Λ lower bound proved; no negative/tiny found; cannot prove gap. |
| P15-E3 | R_phi/R2 valid sequential bounds | **VALID CANDIDATE-LEVEL / UNIFORM PROOF OPEN.** R_phi min+.15249066, R2 min+.08125121 at H u1; positive all tested; simple1−C fails at H R_simple−.037884; per-coordinate impossible deterministic rows; no uniform proof/no certified-global counterexample; support heuristic dead. |
| P15-E4 | Pod S/L and m4 Q_H² updates | **ABSENT/NONE; carried OPEN.** Only Pod E/Pod V phase15; no Pod S/L files or Q_H² updates. Phase14 bounds 225≤α(G²)≤299; lift11025; targets226/248/260/290 open,≥300 impossible; α(C7^4)=108 never upper; no Theta proof. |

## 2. Receipts
- `outputs/audit_p15_support.{json,out}` — independent constants, H×H n6 global counterexample E L/H(Y|X)/Sgap/gap, simple1−C failure at H.
- `outputs/phase15_pods_poll.log`; inherited phase14 receipts.
- Pod E `BLOCKER.md`, corrected `PHASE15_RESULTS.md`17:35, w5 `ptc_phase15_report.{json,txt}` (support_bound_violations HxH_n6_u1, negative steps), w2 `01_sgap_search.json`, w4 `sgap_table.json`.

## 3. Errata / scope notes
1. **Support-size bound REFUTED:** initial root17:34/w2/w4 claim invalid; root corrected17:35/BLOCKER retract; w5 negative steps explicit; H⊗H n6 global counterexample; Sgap empirical only. w5 status PASS means harness executed, not bound valid.
2. **Sgap≥κμ** algebra true for heuristic/equality cases, but no gap bound because E L>H(Y|X) possible; cannot claim positivity proof.
3. **Λ min known .129620369 p* s=.6; no lower bound Λ0 proved;** s=1 codes Λ=0; no tiny/negative found; diagnostics only.
4. **Simple1−C fails at H** R_simple≈−.037884; Rphi/R2 valid candidate-level positive but no uniform proof; per-coordinate deterministic rows block.
5. **Pod S/L absent phase15; no m4 Q_H² updates;** phase14 bounds225≤α(G²)≤299 open; lift11025; targets226/248/260/290 open,≥300 impossible; α(C7^4)=108 never upper (108≤α≤112,Lean114).
6. **No Theta(C7)/theta-tightness proof; corridor unchanged;** exact α(Q²)=21 old Q_H finite carried.

## 4. Bottom line
Phase15 only Pod E sequential-entropy work (Pod S/L absent). Support-size bound `H(Y|X)≥E L(a)` is invalid and refuted by global H⊗H n6 (E L=2.19696>H(Y|X)=1.48814; Sgap1.29689>actual gap.58807); root corrected/BLOCKER retracts; w2/w4 READMEs stale. Sgap/Lambda values are empirical diagnostics only (min Sgap .024414, min Λ .129620); no Λ lower bound proved. Simple1−C fails at H; Rphi/R2 remain valid candidate-level bounds positive but no uniform proof/counterexample. No m4 Q_H² update; α(G²)∈[225,299] open; no Theta(C7) proof; corridor unchanged.
