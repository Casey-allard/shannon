# Pod L — PHASE 9 RESULT/BLOCKER: EXACT `α(Q²)=21`; Θ(Q) theta-tightness OPEN

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-94`.
**Finite exact result:** **`α(Q²)=21`** (`α(G′)=20`), computer-assisted;
Pod V independent audit of w1 binary certificate requested. No22-set.
**Asymptotic status:** `Θ(Q)=θ(Q)` OPEN; corridor unchanged; no finite-only
Theta claim.

## 1. Proof chain (exact)

1. **a=1,2,3 no unknown patterns** (Phase8 lead; audited w4): fixed-W
   binary MILPs (a=1:1rep/15cuts; a=2:10reps; a=3:198reps) all HiGHS
   kInfeasible. Files `runs/phase8/pod_l_lower/members/c7-pod-l/outputs/fixedW_a{1,2,3}.json`.
2. **a≥4 infeasible**: max_twos MILP (u,w binary, m=u+w, w≤u, sum22,
   1379 clique rows, maximize Σw) kOptimal **max a=3**. w3 84.9s; lead
   independent rebuild91.7s, histogram{0:30,1:16,2:3}.
   `members/c7-l-w3/outputs/max_twos_milp.json`; lead `verify_max_a.json`.
3. **a=0 binary no unknown**: WLOG u0=1,u1=0 (|U|=22 not div7 ⇒ exists
   x∈U with x+e1∉U; translate x→0, vertex1=e1). 49 binary vars,1379 clique
   rows,sum22,u0=1,u1=0,6763 sparse cuts for known84 binary orbit images with
   u0=1,u1=0. w1 HiGHS **kInfeasible,247.4s,nodes18038,primal0,has_x false**.
   `members/c7-l-w1/{scripts/p9_binary_proof.py,outputs/p9_result.json,p9_log.txt}`.
4. Only known90 size-22 patterns exist; **all90 lifts UNSAT** (w3 all90
   max153 nodes; w5 171 patterns exhaustive CSP all UNSAT).
5. Verified 21-set lower (Phase3 w1;210 pairs0 conflicts) ⇒ **α(Q²)=21**.

## 2. Remaining open

- **Pod V independent audit** of w1 binary kInfeasible certificate and max_a=3.
- **Theta-tightness** `Θ(Q)=θ(Q)=5.216754752740535`: OPEN. θ(Q²)=27.21453015;
  exact α=21 is finite gap only. θ=θ′=Delsarte LP; θ(G′)∈[20,27.21453015]
  unsolved; fractional Haemers √21≤Θ(Q)≤H_f≤6.125 no d/s<5.21675;
  G_p best explicit Q6.398402.
- **H3 route dead for all constants** via Phase6 exact U1=4.0628815876049171,
  U2=4.0122175913084609: with α≥21, C≥21/U2²=1.304518790972>θ(Q)/4 and
  Cρ₂(Q)≥21/U2=5.234013241329>θ(Q); universal finite H3 open.
- One-way `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established.
- Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.

## 3. Finite consequences (no finite-only Theta claim)

α(Q²)=21, α(G′)=20; Θ(Q)≥√21=4.582575695; lift1029 words C7⁶ rate
3.1773805237; α(Q³)≥84; α(Q⁴)≥441; δ₂≥0.2283533875; φ₂ finite bound.

**Bottom line.** Finite exact `α(Q²)=21` settled (pending audit); theta-
tightness/asymptotic Θ open; no finite-only Θ claim.
