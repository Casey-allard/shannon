# c7-v-w3 — Phase-19 independent adversarial audit: Bellman V=1 contraction REFUTED at positive-probability prefixes; canonical potential equivalent to target; tangent Q_C0 valid but no SOS/global proof; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-128`
**Write scope:** `runs/phase19/pod_v_verify/c7-v-w3/` only; phase0–18 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 6 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 19; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase19 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Neither Pod E nor Pod S root `PHASE19_RESULTS`/README present at close—worker outputs/READMEs only.
>
> ## Bellman V=1 contraction — REFUTED at tested thresholds/positive-probability prefixes
> `M_i(π)=E[C_{i+1}C_{i+2}C_{i+3}|π]`. Tested `ρ³=exp(−block target−3c)` (tight; `c=.027083737`) and `exp(−block target)` (loose).
> - **H u1:** `max M=.5878471828`; tight threshold `.5878471828` ratio **1.0**; loose `.63760453` ratio `.921962`. All49 H prefixes ratio1 tight boundary. **H×H** same values/ratios.
> - **Failures:** **p1³** `max M=1.0` at `x=5` deterministic path (positive prob `.0273843`; `C=1` triple) vs tight `.6096729` ratio **1.640224**, loose `.6612776` ratio **1.512224**. p1×p2: `M=.868401` ratios **1.35870/1.25267**. p2 n2: `.868401` ratios **1.15210/1.09135**. S62 ratio **1.40364/1.29410**; S65 ~**1.41870/1.3080**; p* **1.32299/1.21974**; p1⁴/p2²/p1⁶ similar (w2,w4,w5 all agree).
> - **This refutes only uniform V=1 pointwise contraction; not R_full.** Overall expectation over prefixes remains positive: p1³ `R_full=.61499971`, p1×p2 `.46591458`, p2 `.26091468`, S62 `.24157123`, p* `.23834819`, H `.08125121`, H×H `.16250242`. No `R_full≤0`/counterexample found.
> - No state-dependent `V/ρ` potential found by workers; no Bellman LP/SOS potential constructed; no positive-probability cycle making `R_full≤0`.
>
> ## Bellman operator theory — valid equivalence, not independent proof
> - `T_A V(π)=E[C_{i+1}C_{i+2}C_{i+3}V(π_{i+3})|π]`: iterating at root gives `E[Z]=E[∏C_j]` (**R_rep route**).
> - `T_B V(π)=E[q_{i+1}(Y)…q_{i+3}(Y)V(π_{i+3})|π]`: root gives `C_full=E[∏q_j(Y_j)]` (**R_full route**). At n=3 root `M_A=E Z` vs `M_B=C_full`; differ at p2/p1×p2/S62/S65/p*/S20; coincide H/uniform/p1 powers/H×H.
> - Canonical `W_A(π)=E[∏ remaining C_j|π]` has `T_A W_A=W_A` eigenvalue1; similarly `W_B` for path probabilities. Scaled `V=W/ρ^{n−i}` gives `T V=ρ³V` **exactly**; root `V≤1` ⇔ `E[Z]≤ρ^n` or `C_full≤ρ^n` ⇔ desired R bound. **A state-dependent super-solution with terminal≥1 is equivalent to the target, not an independent shortcut.**
>
> ## Tangent cubic `Q_C0` — valid finite lower bound, no universal/SOS proof
> - `ln C≤ln C0+C/C0−1` ⇒ **`L_C0=1−ln C0−C_full/C0−T≤R_full`**, equality at `C0=C`. Correct `Q_C0=m²L=m²(1−ln C0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_y W a`. Prompt/assigned formula had extra `m²/C0` and missing `m` on target; w1/w4/w5 agree corrected formula.
> - `H` at `C0=1`: `L=−.03788422978` (negative tangent, **not** failure of R_full). At `C0=C_H=.58784718`: `L=R_full=.08125121109`; roots `C0∈[.402908846,.905589638]`. p1, p2, p1³, p1×p2, uniform, H×H, p_outer values match w4/w5; `Q1` values e.g. p1 `.1524022`, p2 `.1585076`, p1³ `.2289047`, p1×p2 `.1985705`, uniform `.0228611`, H×H `−.2456384`, p_outer `−.8761566`.
> - **Five known points incl. p_outer:** common `C0` interval `[.402908846,.405824366]`; maximin `C0*=.404881749`, `min L=.002224737>0` (H active lower, p_outer upper). w2 39-point minimax `C0=.588`, min tangent LB `.0812511773` (slightly below H R_full by3.4e−8; finite points only). w1 random vertices at `C_H` minQ `.31936>0`; SLSQP from H `.08125121108766` with `p_min≈−1.55e−14` infeasible tolerance—not feasible below H.
> - **No SOS/PSD/Gram certificate; no universal cubic inequality; Q cubic nonconvex; single C0 not multiplicative; n6 non-product not reduced to P3.** Finite tangent positivity is not a global proof.
>
> ## Prior erratum — invalid Phase-18 abstract nonordering witness cited by me; retract
> - Phase-18 synthesis: abstract witness `R_full=4.4394>R2=.0173` used unnormalized q entries (`ΣZ=.0236`), **invalid**; my Phase-18 audit cited it—**retract citation**. Nonordering of `R_full` vs `R2` is still true with a **valid normalized** 2×2×2 Dirichlet sample `R_full=1.01614>R2=.93996`; w3 example `E lnZ−ln C_full=−.056048` gives `R_full<R2`. `R_full` remains a valid lower bound on `H−L` (my Phase-17 error remains corrected).

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P19-E1 | Bellman V=1 contraction | **REFUTED at tested thresholds/positive-prob prefixes.** p1³ M=1 ratios1.64022 tight/1.51222 loose; p1×p2,p2,p*,S62,S65 fail; H/H×H saturate tight1. Failure refutes uniform V=1 only; R_full overall positive, no R_full≤0. |
| P19-E2 | canonical Bellman theory | **VALID EQUIVALENCE THEORY/NO PROOF.** A→R_rep, B→R_full; W eigenvalue1 scaled gives ρ³ exact; root super-solution≤1 equivalent to target; not independent shortcut; no V/ρ/LP/SOS/cycle counterexample. |
| P19-S1 | tangent Q_C0 lower bound/optimization | **VALID FINITE TANGENT.** L≤R_full equality C0=C; H at C0=1 −.037884, at C_H .081251; five-point interval [.402909,.405824] minL .002225; 39-pt minimax C0=.588 minLB .081251177; no universal proof; SLSQP tiny negative p slack. |
| P19-S2 | polynomial/SOS/PSD certificate | **NO SOS/PSD CERTIFICATE.** No Gram/dual/PSD matrix; w2 only tangent values; w4 explicitly no SOS/convexity; finite tangent positivity not global nonnegativity; Q cubic nonconvex. |
| P19-S3 | prior witness/Pod L/Theta | **PRIOR WITNESS RETRACTED; NO Θ(C7) PROOF.** Phase18 abstract nonordering witness unnormalized/invalid; normalized sample exists; Pod L absent; roots absent at close; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p19_receipts.{json,out}` — Bellman M/ρ³ ratio recomputation, V=1 failure list, canonical W equivalence, tangent Q values/equality/interval, prior witness retraction.
- `outputs/phase19_pods_poll.log`; inherited receipts.
- Pod E w2 `01_bellman.json`, w3 `01_bellman_multipliers.json`, w4 `prefix_multipliers.json`, w5 `ptc_phase19_report.{json,txt}`/README.
- Pod S w1 `01_eval_Q.json`/`02_min_Q.json`/summary, w2 `01_tangent_q.json`, w3 `01_qc0_scan.json`/`02_dual_intervals.json`, w4 `01_C0_tangent.json`/README, w5 `tangent_audit.json`/verify/README.

## 3. Errata / scope notes
1. **Prior nonordering witness invalid:** Phase18 abstract `4.4394>R2=.0173` used unnormalized q; retract my citation. Nonordering true via normalized Dirichlet sample `R_full=1.01614>R2=.93996`; w3 example `R_full<R2`; R_full valid on H−L.
2. **Bellman V=1 fails:** p1³ M=1 positive-prob prefix ratios1.640224/1.512224; other failures p1×p2,p2,p*,S62,S65,p1⁴,p2²,p1⁶; H/H×H saturate tight ratio1. Refutes uniform V=1 contraction only; overall R_full positive; no R_full≤0.
3. **Canonical W eigenvalue1 scaled ρ³:** equivalence to target, not independent proof; no V/ρ/LP/SOS constructed/cycle counterexample.
4. **Tangent Q_C0:** corrected formula `Q=m²L`; prompt normalization error flagged. H at C0=1 negative `−.037884` not R_full failure; C0=C equality; five-point common interval narrow, 39-pt minimax C0=.588 minLB `.081251177`; finite only; SLSQP tiny negative p slack; no SOS/PSD/global cubic proof.
5. **No Theta proof; Pod L absent; roots absent at close;** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite carried.

## 4. Bottom line
Phase19: uniform V=1 three-step Bellman contraction is **refuted** at positive-probability prefixes (p1³ M=1 ratios1.640/1.512; H/H×H saturate1; many candidates fail), but this does not make R_full negative—overall R_full remains positive. Canonical state-dependent W has eigenvalue1; scaled gives ρ³ identity equivalent to desired bound, not an independent proof. Tangent `L_C0` is a valid lower bound/equality at C0=C; H at C0=1 gives negative tangent; known-point maximin C0*=.40488175 minL=.00222474; no SOS/PSD certificate or universal cubic proof. Prior Phase18 nonordering witness invalid (unnormalized), retracted; nonordering true via normalized example. Pod L absent; no Θ(C7) proof; corridor unchanged.
