# c7-v-w3 — Phase-6 independent adversarial audit: Pod L exact α(Q²)/θ-tightness and Pod S H3 constant / ρ₂(Q) certificates

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-83`
**Write scope:** `runs/phase6/pod_v_verify/c7-v-w3/` only; phase0–5 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 8 candidate verdicts, 9 errata/scope notes.

> ## FINAL ANSWER (at lead close)
> **No complete proof; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
>
> **Pod L:** rigorous finite bounds remain **`21 <= alpha(Q^2) <= 22`; exact value OPEN in `{21,22}`. No 22-set.** Phase-6 orbit enumeration is **incomplete**. w3's earlier `completed:true` was a scripting bug (HiGHS status1 timeout treated as completion); w3 retracted/corrected it to `completed:false` with `last_status status1 Time limit reached`. w3 tested 76 orbits; w1 stopped_by_lead_deadline known_total86/global union88 (lead reported91); w4 snapshot known90 `completed:false`; all known orbit lifts UNSAT. **No upper-21 proof; do NOT claim exact α(Q²)=21.**
>
> **Pod S:** **H3 with `C<=5/4` is now RIGOROUSLY REFUTED** by two independent exact rational/interval dual certificates for `rho2(Q)` (w1 `U1=4.0628815876`; w4 `U2=4.0122175913`; exact rational LDL PD all 25 blocks independently re-verified by me for both). With the exact 21-set `alpha(Q^2)>=21`, H3 ⇒ `C>=21/rho2(Q)^2`. From w4 `U2`: **`C >= 1.3045187909715739 > theta(Q)/4 = 1.3041886881851337`** (gap `0.0003301`); since `rho2(Q)>=4`, every H3 constant satisfies `4C >= 5.21807516 > theta(Q)`, so the **n=1 Fekete/separation route `F2(Q)<=C rho2(Q)<theta(Q)` is rigorously dead for EVERY H3 constant**. **H3 constant itself remains OPEN**; this says nothing against `F2(Q)<theta` via n≥2.
>
> **Paley13:** reported exact rational dual+LDL certificate `rho2(P13)<=3.000053`, `alpha(P13^2)=13` (witness+theta sandwich) ⇒ rigorous `C>=13/(3000053/1000000)^2=1.4443934087598571` (w2; root labels rigorous; I did not rerun 53×53 LDL/MILP). Paley37 numeric `R~2.290852` pending rational certification; H3 open; no unbounded-ratio family; no `F2(Q)<theta` proof.

## 1. Pod L — verdicts

| id | claim | verdict |
|---|---|---|
| P6-L1 | w3 `completed:true`, 76 orbits, all lifts false | **OVERCLAIM RETRACTED/CORRECTED**. `enumerate_m22_resume.py` line169 `completed=(res.status!=0 or res.x is None)` treated HiGHS status1 Time limit as completed. w3 submission P6-2 retracts; current `m22_resume_final.json` has `completed:false`, `last_status {status:1, Time limit reached, primal_status None, 'timeout/incomplete, NOT proof of infeasibility'}`, 76 orbits all lift False. Exact α=21 NOT proved. |
| P6-L2 | Phase-6 orbit enumeration / search for 22-set | **OPEN / INCOMPLETE**. Observed at close: w3 76 orbits; w1 stopped_by_lead_deadline known_total86/union88 (lead reported91), 11 new orbits all lift UNSAT; w4 `phase6_audit` snapshot union distinct87 all valid/lift UNSAT; w4 `full_known_status` known90 `completed:false`; w5 exhaustive CSP on 145 known patterns all UNSAT but explicitly not all orbits. Lead `dfs_m22` "DONE sols0 nodes3 orbits0 time0" is trivial/buggy, `dfs_count_log` 67M nodes sols0 incomplete; w4 02_dfs scratch empty; none is exhaustive. No `M22_FOUND`/22-set. Bounds remain `[21,22]`; exact open. |
| P6-L3 | Phase-4 upper22 chain / lower21 | **VALID / EXACT**: independently re-audited (`audit_phase4_upper22.py`): 1379 cliques; ILP opt23; m0≥2 max22 ⇒ 0/1; orbit147 all binary size23 supports; no-good MILP infeasible; hom UNSAT23 nodes; lower21-set 0 conflicts. This remains the rigorous finite interval in phase6. |
| P6-L4 | θ-tightness, θ′, fractional Haemers Q_H | **VALID NEGATIVE / OPEN**: no strict multiplicative bound below θ(Q)=5.216754752740535; θ=θ′=Delsarte from phase3/4; θ(Q²)=θ(Q)²; θ(G′) SDP unsolved; fractional Haemers only `[√21,49/8=6.125]`; no F2(Q)<θ proof; one-way implication only. |

## 2. Pod S — verdicts

| id | claim | verdict |
|---|---|---|
| P6-S1 | w4 rigorous certificate `rho2(Q)<=U2=200610879565423044961/50000000000000000000=4.012217591308461`; ⇒ `C>=21/U2^2=1.3045187909715739>theta(Q)/4=1.3041886881851337`; C≤5/4 false and n=1 separation dead for every H3 constant | **VALID / EXACT RATIONAL CERTIFICATE (H3 constant open)**. Independently exact-Fraction LDL verified all 25 blocks `(Z_numerators+2I)/100000` PD True (0.4s; `audit_h3_w4_rigorous_cert.py`). Exact arithmetic: `U2=4.012217591308461`; `C_lower=52500000000000000000000000000000000000000/40244725000012669432668681210969027491521=1.3045187909715739`; gap over θ/4 `0.00033010278644`; `(5/4)U2²=20.1223625<21`. Since ρ₂(Q)≥4 and any H3 C≥C_lower, `Cρ₂(Q)≥4C≥5.21807516>θ(Q)`: n=1 separation `F2(Q)≤Cρ₂(Q)<θ(Q)` impossible for every H3 constant. w5 independently recomputed U/arithmetic true; root PHASE6_RESULTS §2 states this stronger consequence correctly. w4 README bottom decimal typo `1.304476` should be `1.30451879`; root correct. |
| P6-S2 | w1 rigorous certificate `rho2(Q)<=U1=6750619937254401339278936914885698946979039/1661534994731144841129758825350430720000000=4.0628815876049171`; `(5/4)U1²=20.63376<21`; `C>=1.272187>5/4` | **VALID / EXACT RATIONAL CERTIFICATE (weaker than w4)**. Independently exact-Fraction LDL all 25 blocks PD True (`audit_h3_rigorous_cert.py`); exact arithmetic `U1<4.0987803`, `(5/4)U1²=20.63375849<21`, `C>=1.272187033114287>5/4`; w5 audit PASS. Kills C≤5/4 consistently with w4 stronger U2. |
| P6-S3 | Paley13 rigorous `C>=13/(3000053/1000000)^2=13000000000000/9000318002809=1.4443934087598571`; Paley family theorem; Paley37 numeric2.290852 | **Paley13 REPORTED/CORROBORATED EXACT; Paley37 NUMERIC-ONLY**. w2: α(P13)=3 exact; θ(P13)=√13 (vertex-transitive self-complementary); explicit 13-set in P13² 156 pairs0 conflicts; θ sandwich α(P13²)=13; rho2(P13)≤3.000053 by rounded invariant dual with zero rational residual + exact LDL 53 pivots; w5 verifies construction/witness/theta. I did not rerun 53×53 LDL (full matrix not stored in JSON) or 81s MILP; reported. w3 Paley line-code theorem valid (`Θ(P_q)=θ(P_q)=√q`, q≡1 mod4); Paley37 R numeric2.290852/conservative2.289547 pending rational dual cert; root labels exact Paley13 vs numeric Paley37. |
| P6-S4 | Overall H3 universal finite constant | **OPEN / CORRECT NEGATIVE**. H3 constant open; no unbounded-ratio family; phase5 size-dependent marginalization bound stands; rigorous lower C≥1.4443934 (Paley13); numeric C≥2.290852 (Paley37); no F2(Q)<θ proof; corridor unchanged. Root careful: C≤5/4 rigorously false; n=1 route rigorously dead for every H3 constant; H3 itself open. |

## 3. Independent receipts in `outputs/`
- `audit_h3_w4_rigorous_cert.{json,out}` — exact Fraction LDL all 25 w4 blocks PD True; exact U2/C_lower vs θ/4 gap, C>θ/4.
- `audit_h3_rigorous_cert.{json,out}` — exact LDL all 25 w1 blocks PD True; exact U1, (5/4)U1²<21, C_lower>5/4.
- `w4_C_vs_threshold.out` — exact C_lower=21/U2² vs θ/4 and U threshold.
- `audit_phase4_upper22.{json,out}` — rigorous upper22 chain re-audit.
- `audit_h3_incompatibility.{json,out}` — phase5 numeric conditional note.
- `phase6_pods_poll.log`.

## 4. Errata / scope notes
1. **w3 `completed:true` bug**: fixed to `completed:false`; status1 timeout not infeasibility. Root/Pod should not claim exact α=21; bounds `[21,22]` open.
2. **Lead DFS logs not evidence**: dfs_m22 sols0 nodes3 time0 trivial/buggy; dfs_count sols0 at67M nodes incomplete; w4 02_dfs scratch empty; known orbit counts 76–91 evolving; all known lifts UNSAT, enumeration not exhausted.
3. **w4 README decimal typo `1.304476` → exact `1.3045187909715739`**; root §2 correct. w4 held-out threshold θ/U2=1.3002173 also below forced C_lower.
4. **w4/w1 certificate rigor scope**: exact PD blocks and arithmetic corollary independently verified by me; U2/U1 derivation from rational dual + exact trig residual intervals in their scripts; w5 independently recomputed U/arithmetic. Under certificates, C≤5/4 rigorously false and n=1 separation dead for every H3 constant; H3 constant open; F2(Q)<θ via n≥2 open.
5. **Paley13 w2 exact cert reported** not independently rerun by me; Paley37 numeric SCS only pending rational certification.
6. **No finite-level value is a Θ(C7) bound**; corridor unchanged; no new H<θ; no complete proof.

## 5. Bottom line
Pod L: no exact α(Q²), no θ-tightness/fractional Haemers improvement; bounds `[21,22]`, no 22-set, enumeration incomplete. Pod S: H3 constant open, but rigorous rational certificates for ρ₂(Q) refute C≤5/4 and kill the n=1 separation route for every H3 constant; Paley13 gives rigorous C≥1.4443934, Paley37 numeric2.29 pending. No F2(Q)<θ proof; no Θ(C7) change.
