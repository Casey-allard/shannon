# c7-v-w3 — Phase-7 independent adversarial audit: Pod L exact α(Q²) and Pod S weak-TRMI / hit-code claims

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-87`
**Write scope:** `runs/phase7/pod_v_verify/c7-v-w3/` only; phase0–6 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 6 candidate verdicts, 7 errata/scope notes.

> ## FINAL ANSWER (at lead close)
> **No complete proof; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
>
> **Pod L:** rigorous finite bounds remain **`21 <= alpha(Q^2) <= 22`; exact value OPEN in `{21,22}`; no 22-set.** Phase-7 canonical known union is **90 Aut-orbits**, all lifts UNSAT. Resumed MILPs did **not** reach infeasibility: w3 `kTimeLimit` elapsed85.8s orbits90 new0 completed false; w4 `kTimeLimit` elapsed180.9s known90 new0 completed false; w1 state completed false known90 new0; lead repeated trials `kTimeLimit` no primal/new; w5 exhaustive CSP on 171 known/random feasible patterns all UNSAT but **not** exhaustive orbit coverage. **No upper-21 proof; do NOT claim exact α=21.**
>
> **Pod S phase 7:** proved **rate ≤ 1/3** for hit-property linear codes over F7 (Alon–Füredi polynomial degree argument, checked), direct sums of `span(1,2,3)` tight at rate1/3, and **weak-TRMI(β) for β ≤ 1/16 on the uniform-code u1 minimizer class**: `R >= [(2/3)ln7 − ln theta]/ln theta = 0.0817265570919 > 1/16`. Direct R=0.093411091947. **General weak-TRMI on the whole window remains OPEN** (non-uniform u1 faces and s>u1 global minimizers only sampled; no proof/counterexample). TRMI(1/8) remains refuted at the u1 boundary `0.093411 < 1/8`; the weak β≤1/16 statement is not contradicted. No closure proof; no all-n Theta bound. Lead's quoted `0.08196` was a typo; correct `0.081726557`.

## 1. Pod L verdicts

| id | claim | verdict |
|---|---|---|
| P7-L1 | Resumed orbit enumeration from known union90; all lifts UNSAT; MILPs time-limited without infeasibility | **OPEN / INCOMPLETE**. w3 `resume_from90`: known90 lifts all false maxnodes153 time53.1s; cuts10691; MILP `kTimeLimit` elapsed85.8 orbits90 new0 completed False. w4 `phase7_enum_progress`: initial90 total90 cuts10691 completed false `kTimeLimit` elapsed180.9 interval[21,22]; earlier run stopped on bad all-zero solution; second no new. w1 `state_p7`: completed false known_total90 seeded90 new_count0; second run no new. Lead `p7_run/p7_test`: repeated `kTimeLimit` ~21–23s no solution; lead `p7_sym` lex-symmetry seeded90 cuts10691 still running no result; `sampled_new_orbits.json` new=[]. No `M22_FOUND`; no status2 infeasible. **Transient w3 bug**: first `resume_random_highs.py` run on time limit with `col_value=None` logged all-zero `m` as "NEW orbit91" and saved bogus `progress_random.json`; fixed to skip None/invalid, old file removed, current log "invalid/zero primal sum0 max0 miss1"; do not cite 91/all-zero. |
| P7-L2 | w5 CSP on 171 feasible size-22 patterns all UNSAT | **VALID PARTIAL NEGATIVE / NOT global coverage**. 151 phase7 collected +20 fresh random =171; shapes 142 binary +20 integer m_x=2; all lift UNSAT (335601 nodes,23.7s,max45497); w5 explicitly says enumeration not exhausted, not proof α=21. Lead `mcmc_log` steps0/tries145M/acc0/new0 is buggy/trivial; w1/w4 C++ DFS/cp scratch empty/incomplete; no evidence. |
| P7-L3 | Bounds `[21,22]`; theta-tightness/fractional Haemers unchanged; phase6 exact H3 certificates U1/U2 | **VALID NEGATIVE / OPEN**. Phase-4 upper22 chain independently re-audited valid; lower21-set exact. w2 phase7_summary correctly uses exact U1=4.062881587604917,U2=4.012217591308461; `C≥21/U2²=1.30451879097>theta/4`; `Cρ₂(Q)≥21/U2=5.234013>theta` so H3 cannot imply F2(Q)<theta; theta-tightness/fractional Haemers open (bracket `[√21,6.125]`, θ(G′) range[20,27.21453] unsolved). Note older phase6 Pod L PHASE6_RESULTS §2 text still quotes numerical ρ₂(Q)≤4.0065661; superseded by phase6 Pod S exact certificates/PHASE6_SYNTHESIS; phase7 w2 summary correct. |

## 2. Pod S phase-7 weak-TRMI/hit-code verdicts

| id | claim | verdict |
|---|---|---|
| P7-S1 | Hit-code rate ≤1/3 (Alon–Füredi); direct sums tight; uniform-code u1 weak-TRMI `R ≥ [(2/3)ln7−lnθ]/lnθ = 0.0817265570919 > 1/16`; direct R=0.093411091947 | **VALID / PROVED SUBCASE**. Proof checked: `P(x)=∏((x·g_j)^2−9)` over F7 degree2n, `P(0)=(−9)^n≠0`; hit gives factor zero for m≠0; `P−P(0)` nonzero degree≤2n vanishes on all F7^k; Alon–Füredi deg≥k(q−1)=6k ⇒ n≥3k. Direct sum `K0=span(1,2,3)` hit (all 6 nonzero t have coord3/4). Independent `audit_p7_weak_trmi.py`: direct sums k=1..5 all nonzero messages hit (0 uncovered), P0 mod7 =6/1 nonzero; θ=3.317667207394096, u1=0.5549581320873712; bound=0.08172655709192699>1/16; hyperplane R=0.09341109194701235<1/8 and >1/16. w5 exact `u1_cert` verifies W_u1 eigenvalues, p uniform on H, `W^⊗3p=θ^-3 1`, N_a/H, Λ; audit PASS; w3 exhaustive n3,k1 count8 rate1/3 bestR0.093411; face samples n2/n3 minR0.58/0.70 >1/16 (not exhaustive). Lead 0.08196 typo corrected to 0.081726557. |
| P7-S2 | General weak TRMI(β) for all global minimizers on `[u1,3/5]` | **OPEN / CONDITIONAL (only subcase proved)**. w2 reductions checked valid: m≥θ^-n⇒L≤nlnθ; KKT p_x≤m; m≥Σp_x²⇒H≥H2≥L; I_q≤L (s≤1,Λ≥0) and I_q≤H; R=nΔ/I_q≥(H−L)/L; sufficient H≥(1+β)L. Known candidates all pass >1/16 (hyperplane .093411, s=.6 p_H .116945, p* .145288, uniform n1 .83941); w3 face samples n2 .58015/n3 .70048 >1/16. Open: entropy floor H≥(17/16)L for non-uniform u1-face points and s>u1 global minimizers; global optimality open. Outside window s=.7-.95 n2 crystals .0607-.0616<1/16, so upper window 3/5 essential; no all-window proof/counterexample. w4 KKT outputs exist; not deeply re-audited by me. |
| P7-S3 | w5 Phase7 audit PASS; no complete weak-TRMI/closure proof | **OPEN / CORRECT NEGATIVE STATUS**. w5 `phase7_audit.log/README`: exact u1 ratio/Iq, analytic bound matches w1, worker crosschecks consistent, discrepancies only lead 0.08196 quote; PASS. No closure proof or full weak-TRMI proof; no finite-only Θ(C7) claim. |

## 3. Independent receipts in `outputs/`
- `audit_p7_weak_trmi.{json,out}` — independent constants, direct-sum hit checks k=1..5, P0 nonzero, bound>1/16, hyperplane ratio.
- `audit_phase4_upper22.{json,out}` — rigorous upper22/lower21 chain re-audit.
- `phase7_pods_poll.log`.
- Inherited phase6 receipts `audit_h3_rigorous_cert`, `audit_h3_w4_rigorous_cert` (exact U1/U2 PD/arithmetic).

## 4. Errata / scope notes
1. **w3 transient all-zero orbit91 bug**: fixed; old progress_random removed; do not cite 91/all-zero; known90.
2. **Lead mcmc/dfs/sample not evidence**: mcmc steps0 acc0; sample only known90; w1/w4 DFS scratch empty; lead p7_sym no result. All MILPs `kTimeLimit`, no status2.
3. **Phase6 Pod L PHASE6_RESULTS H3 text stale** (numeric ρ₂≤4.0065661); phase6 Pod S exact certificates U1/U2 supersede; phase7 w2 summary correct; use PHASE6_SYNTHESIS.
4. **Lead 0.08196 typo → correct 0.081726557**; w1/w5/our computation agree.
5. **Pod S proved only uniform-code u1 subcase**; non-uniform u1 faces and s>u1 global minimizers open; face samples not exhaustive; TRMI(1/8) already refuted at u1 ratio.093411<1/8; weak β≤1/16 survives class; no closure proof.
6. **No finite α(Q²)/weak-TRMI subcase is a Θ(C7) bound**; corridor unchanged; no complete proof.

## 5. Bottom line
Pod L: known90 orbits all lift UNSAT but MILPs time-limited with no new orbits/completion; bounds `[21,22]`, no 22-set, no upper21 proof; theta-tightness/fractional Haemers unchanged. Pod S: hit-code rate≤1/3 and weak-TRMI(1/16) on uniform-code u1 class proved (bound0.081726557>1/16; direct .093411); general weak-TRMI open; no closure proof. No complete proof; no Θ(C7) improvement.
