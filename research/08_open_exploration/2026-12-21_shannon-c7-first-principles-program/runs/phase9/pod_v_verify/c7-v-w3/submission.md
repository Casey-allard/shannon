# c7-v-w3 — Phase-9 independent adversarial audit: Pod L EXACT α(Q²)=21 and Pod S collision/entropy target

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-95`
**Write scope:** `runs/phase9/pod_v_verify/c7-v-w3/` only; phase0–8 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 8 candidate verdicts, 8 errata/scope notes.

> ## FINAL ANSWER
> **YES — a complete computer-assisted proof of the finite exact value `α(Q_H²)=21` (equivalently `α(G′)=20`) now exists; I independently reproduced every critical MILP.**
> **NO — there is still no complete proof of `Θ(C7)=θ(C7)` / theta-tightness / general weak-TRMI/closure; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pod L proof chain (all independently checked):**
> 1. Size-22 code ⇒ row counts `m_x=|S_x|∈{0,1,2}` (phase-4 row-fibre ILP: `m0≥3` max 19 < 22; independently audited), `Σm=22`, `Σ_{x∈C}m_x≤4` for all 1379 maximal cliques of Q; Aut(Q) order 294, Stab0 order 6.
> 2. Known 90 orbits have `a=#{m_x=2}` distribution `{0:84,1:3,2:1,3:2}` (independently verified). **a=1,2,3:** Stab0 W-orbit reps are exactly 1, 10, 198; all 209 fixed-W binary MILPs are `kInfeasible` (I independently re-solved: a1 1/1 9.4s, a2 10/10 19.1s, a3 198/198 50.5s).
> 3. **a≥4:** max-twos MILP (`u,w` binary, `w≤u`, `m=u+w`, Σm=22, clique rows≤4, maximize Σw) → `kOptimal`, max a=3, valid witness 16 ones+3 twos; I independently reproduced `kOptimal` 91.06s, same witness counts, valid; w3 84.88s and lead 91.7s also `kOptimal`.
> 4. **a=0 binary:** normalization `u0=1,u1=0` valid (`|U|=22` not divisible by 7 ⇒ ∃x∈U x+e1∉U; translate x→0). Known 84 binary orbits give 6763 distinct normalized images; 49-binary MILP rows 8143, cuts 6763. **w1 HiGHS: `kInfeasible` 247.4s, nodes 18038, primal0, has_x false. My independent rebuild/re-run (same model rows 8143, cols 49, cuts 6763): `kInfeasible` 402.9s, nodes 17697, primal0, dual0, has_x false.**
> 5. Hence only the known 90 size-22 row-fibre orbits exist; **all 90 lifts UNSAT** (phase-7 w3 all90 max153 nodes; phase-7 w5 exhaustive AC3/MRV CSP on 171 collected patterns incl all90 all UNSAT, 335601 nodes, max45497, 23.7s). No 22-set ⇒ `α(Q²)≤21`; verified 21-point independent set (210 pairs, 0 conflicts) ⇒ `α(Q²)≥21`. **Therefore `α(Q²)=21` exactly.**
>
> **Scope:** finite 49-vertex quotient result only. `α(G′)=20`; `Θ(Q)=θ(Q)=5.216754752740535` remains OPEN; `α(Q²)=21<θ(Q²)=27.21453015` is a finite gap, not asymptotic; one-way `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)` only; no finite-only Θ bound; θ-tightness/fractional Haemers/H3 constant still open. H3⇒F2<θ route dead for every constant via phase6 exact U1/U2.
>
> **Pod S:** no proof and no certified counterexample to `||p||²≤7^{-2n/3}` or `H≥(2/3)n ln7` on `P_n` at u1. n1 analytic bound valid; n2 samples max collision .06317<.07468; n3 hyperplane equality `H=ln49`, collision1/49; n4 products pass; n2 exact global None; SDP/LP bounds .0908>.07468; PSD equality-constraint multipliers impossible (`v^TMv=-||v||²<0` on ker A); no SOS/copositive proof. **Target and general weak-TRMI/closure remain OPEN; no Θ(C7) bound.**

## 1. Pod L verdicts

| id | claim | verdict |
|---|---|---|
| P9-L1 | a distribution known90 | **VALID / EXACT**. `audit_hist.py`: 90 orbits, `{0:84,1:3,2:1,3:2}`, sum22 entries0..2 clique-feasible; Aut294 Stab0 6; raw images 23912. |
| P9-L2 | fixed-W a=1,2,3 infeasible | **VALID / EXACT, independently reproduced**. Independent Stab0 orbit enumeration exactly 1,10,198 reps equal all W orbits containing0 (a2 orbit sizes6×7+2×3=48; a3 6×182+3×7+2×6+1×3=1128=C(48,2)). `audit_fixedW_repro.py`: own highspy 49-binary MILP all209: **a1 1/1 kInfeasible 9.4s; a2 10/10 kInfeasible 19.1s; a3 198/198 kInfeasible 50.5s**. (198 Stab0 reps cover 70 full-Aut triple orbits with redundancy; no missing.) |
| P9-L3 | a≥4 infeasible / max a=3 | **VALID / EXACT, independently reproduced**. `audit_max_a_repro.py`: own 98-binary u,w MILP, 1379 cliques: **kOptimal 91.06s, max_a3, witness counts {0:30,1:16,2:3}, sum22, clique_ok True, w≤u True, valid True**. w3 kOptimal84.88s; lead kOptimal91.7s. ⇒ no a≥4. |
| P9-L4 | a=0 binary normalized MILP | **VALID / EXACT after completion** (earlier timeouts superseded). w1 `p9_binary_proof.py`: 84 binary orbits→6763 normalized cuts, rows8143, cols49, nonzeros158537; **HiGHS kInfeasible 247.4s nodes18038 primal0 has_x False**. My independent `audit_binary_a0_repro.py` same model: **kInfeasible 402.9s nodes17697 primal0 dual0 has_x False**. Normalization valid; no binary support outside known84. |
| P9-L5 | θ-tightness/fractional Haemers/H3 carried | **VALID NEGATIVE / OPEN**. w2 phase9 summary matches phase6 exact U1/U2; C≥21/U2²=1.30451879>θ/4; Cρ₂(Q)≥21/U2=5.234013>θ; H3⇒F2<θ route dead every constant; H3 constant open; θ(G′) SDP unsolved; fractional Haemers [√21,6.125]; no new strict multiplicative functional. |
| P9-L6 | exact α(Q²)=21 proof chain | **VALID / COMPLETE COMPUTER-ASSISTED FINITE PROOF, independently reproduced critical MILPs**. Chain P9-L1–L4 + all90 known lifts UNSAT (phase7 w3 all90 max153 nodes; phase7 w5 exhaustive CSP all171 incl all90 UNSAT 335601 nodes) + lower21 set (210 pairs0 conflicts) ⇒ α(Q²)=21 exactly; no22-set. Finite quotient result only; Θ(Q)=θ(Q) open. |

## 2. Pod S phase-9 verdicts

| id | claim | verdict |
|---|---|---|
| P9-S1 | prove/refute `||p||²≤7^{-2n/3}` or `H≥(2/3)n ln7` on P_n at u1 | **OPEN / NO PROOF NO COUNTEREXAMPLE**. PHASE9_RESULTS16:05, w1 collision theory, w2 README, w3 n2 global, w4 SOS, w5 audit PASS. n1 analytic valid: max collision (1+2u1²)/7=.230851<7^{-2/3}=.273276, H1.52764>1.29727. n2 sampled max collision .063173<target .074680,minH2.84653>floor2.59455; w5 250 LP vertices maxcoll .0613628; w3 exact global None. n3 hyperplane p_H: support49 collision1/49=.020408=target,Hln49=3.891820=floor, rank49 vertex, residuals~1e-17; lead n3 sparse H4.452426>floor,collision.014151<target; w2 13 ascent starts best collision1/49(p_H),others.0143-.0156,H4.35-.44>floor; w5 100 coset mixtures maxcoll.011823≤1/49,minH4.805≥ln49. n4 products pass (collision.002840-.003762<target .005577,H5.808-6.1106>floor5.1891). Relaxations: n2 level1 SDP.090852, autocorr LP.090852, pair majorization.090795 all>target.074680; PSD equality-constraint multipliers impossible (ker A dim7^n−5^n nonzero gives v^TMv=−||v||²<0); need copositive/higher SOS/entropy; no certificate. Sparse random support trials not exhaustive. Rényi-2 target stronger than entropy floor; violation alone doesn't refute TRMI(1/16); n3 floor3.89182 vs sufficient(17/16)nlnθ3.8226; no point between found. |
| P9-S2 | general weak-TRMI/closure | **OPEN / CORRECT NEGATIVE**. w1 no proof/no counterexample; w4 null SOS; w3 n2 None; w2 no counterexample; w5 PASS. Phase7 uniform-code u1 subcase valid (rate≤1/3 ⇒ R≥0.081726557>1/16, direct .093411); no extension to nonuniform u1 faces or s>u1; no closure proof; no finite-only Θ(C7) claim. |

## 3. Independent receipts in `outputs/`
- `audit_hist.{json,out}` — known90 a distribution; Stab0 orbit reps 1,10,198 equal all; phase8 fixedW statuses.
- `audit_fixedW_repro.{json,out}` — independent re-solve all209 fixed-W MILPs: all `kInfeasible`.
- `audit_max_a_repro.{json,out}` — independent max-twos MILP: `kOptimal`, max a=3 valid witness.
- `audit_binary_a0_repro.{json,out}` — independent normalized binary MILP: `kInfeasible`, 402.9s, nodes17697, rows8143, cuts6763, primal0, dual0, has_x False.
- `audit_phase4_upper22.{json,out}`, inherited `audit_h3_rigorous_cert`, `audit_h3_w4_rigorous_cert`, `phase9_pods_poll.log`.

## 4. Errata / scope notes
1. **a=0 binary is NOW CLOSED, not open:** w1 completed `kInfeasible`247.4s nodes18038; I independently reproduced `kInfeasible`402.9s nodes17697 on identical model rows8143 cols49 cuts6763. Earlier phase9 timeouts were intermediate, superseded. Fixes any older interim claim that α remained open.
2. **a≥4 claim is VALID, not merely reported:** w4 final said not independently rerun; I re-ran max-twos MILP `kOptimal` max_a3 valid; lead also `kOptimal`91.7s. a≥4 infeasible stands.
3. **198 a=3 fixed-W reps vs 70 full-Aut triple orbits:** 198 are Stab0-orbit reps on W containing0; independent enumeration exactly198 with orbit sizes sum1128=C(48,2); 70 is full-Aut truncation, redundancy not missing; all209 MILPs independently re-solved infeasible.
4. **exact α(Q²)=21 finite only:** α(G′)=20; Θ(Q)=θ(Q) OPEN; α(Q²)=21<θ(Q²)=27.21453 finite gap; no finite-only Θ(C7) bound; corridor unchanged; H3 constant open; θ-tightness/fractional Haemers open.
5. **Pod S target open:** samples/structured all pass; n2 exact global None (relaxations .0908>.07468); n3 hyperplane equality; n4 products pass; sparse random supports not exhaustive; no proof/no counterexample. Rényi-2 stronger than entropy floor; collision violation alone would not refute TRMI(1/16).
6. **Pod S SOS/PSD:** equality-constraint PSD multipliers impossible; missing copositive/higher-degree/entropy proof; w4 null result.
7. **Carried H3:** exact U1/U2 stand; H3 constant open; H3⇒F2<θ route dead for every constant; no θ-tightness/Haemers improvement.

## 5. Bottom line
**Pod L phase9 proves exact `α(Q²)=21` (equivalently α(G′)=20) computer-assisted: all a≥1 nonbinary patterns eliminated (fixed-W a1 1/1,a2 10/10,a3 198/198 infeasible; max-a=3 optimal) and binary a=0 eliminated (normalized MILP w1 kInfeasible247.4s; independently reproduced kInfeasible402.9s); only known90 lifts UNSAT and verified21-set lower ⇒ exact21. No22-set.** This is a finite quotient result only; θ-tightness/H3/fractional Haemers/Θ(Q)=θ(Q) remain open, corridor unchanged. Pod S phase9: no proof/no counterexample to collision/entropy target; relaxations/SOS insufficient; target and general weak-TRMI/closure open.
