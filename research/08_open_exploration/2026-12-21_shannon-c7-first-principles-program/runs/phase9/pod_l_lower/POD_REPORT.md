# Pod L — PHASE 9 POD REPORT: **EXACT `α(Q²)=21`**

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-94` (`solve-p9-l`).
**Phase-9 dir:** `runs/phase9/pod_l_lower/`.
**Full report:** `PHASE9_RESULTS.md`; blockers/result: `BLOCKER.md`; ledger:
`LEDGER.md`; roster: `ROSTER.json`; machine report: `POD_REPORT.json`.

## Executive verdict

**`α(Q²)=21` EXACTLY** (`α(G′)=20`), computer-assisted; Pod V independent
audit of w1 binary certificate requested. No 22-set exists. Corridor
unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**No finite-only Θ claim:** `Θ(Q)=θ(Q)` remains OPEN; exact α=21 is a finite
value, not an asymptotic statement.

## Proof chain

1. **a=1,2,3 no unknown patterns** (Phase8 lead; audited w4): write
   `a=#rows m_x=2`; known90: a0:84,a1:3,a2:1,a3:2. Fixed-W binary MILPs:
   a=1 (1 Wrep,15 cuts), a=2 (10 Wreps), a=3 (198 Wreps) — all HiGHS
   kInfeasible (a3 total10.8s). Files phase8 `fixedW_a{1,2,3}.json`.
2. **a≥4 infeasible:** max_twos MILP (u,w binary,m=u+w,w≤u,Σm=22,
   1379 clique rows, maximize Σw=a). w3: **kOptimal max a=3**,84.9s,
   witness16 ones+3 twos (`members/c7-l-w3/outputs/max_twos_milp.json`).
   Lead independent rebuild: **kOptimal max_a=3**,91.7s, histogram
   `{0:30,1:16,2:3}` (`members/c7-pod-l/outputs/verify_max_a.json`).
3. **Binary a=0 no pattern outside84 known orbits** (w1):
   normalization WLOG u0=1,u1=0 (|U|=22 not divisible by7 ⇒ exists x∈U with
   x+e1∉U; translate x→0, vertex1=e1). Model:49 binary vars,1379 clique
   rows Σu≤4,Σu=22,u0=1,u1=0,6763 sparse cuts `Σ_{i∈S}u_i≤21` for all
   known84 binary orbit images S with u0=1,u1=0. w1 HiGHS:
   **`HighsModelStatus.kInfeasible`,247.4s,nodes18038,primal_status0,
   has_x false**. Files `members/c7-l-w1/scripts/p9_binary_proof.py`,
   `outputs/p9_result.json`, `p9_log.txt`. Lead independently computed same
   **6763** cuts from own Aut(Q).
4. **Only known90 size-22 row-fibre patterns exist**; all90 lifts **UNSAT**
   (Phase7 w3 all90 max153 nodes; w5 171 collected patterns exhaustive
   AC-3+MRV all UNSAT,335,601 nodes). No size-22 code.
5. Verified Phase-3 **21-set** lower (w1 q2_ils_cpp;210 pairs0 conflicts;
   lead/w4/PodV verified) ⇒ **α(Q²)=21 exactly**.

## Lead's checks

- Independent rebuild max_twos: kOptimal max_a=3,91.7s.
- Independent normalized binary cut count:6763 (matches w1).
- Own binary MILP timed out85s under contention; w1's 8-thread heur0 run
  completed kInfeasible247.4s. No new pattern; no22-set; no SAT lift.

## Finite consequences (no finite-only Θ claim)

`α(Q²)=21`, `α(G′)=20`; `Θ(Q)≥√21=4.582575695`; lift1029 words C7⁶ rate
`1029^{1/6}=3.1773805237`; `α(Q³)≥84`; `α(Q⁴)≥441`;
`δ₂≥1−21/27.214530150240957=0.2283533875`. `θ(Q²)=27.214530150240957`;
`θ(Q)=5.216754752740535`; α=21<θ(Q²) finite gap only.

## Theta-tightness / H3

`Θ(Q)=θ(Q)` OPEN; θ=θ′=Delsarte LP; `θ(G′)∈[20,27.214530150240957]`
unsolved; fractional Haemers `√21≤Θ(Q)≤H_f≤6.125`, no d/s<5.21675; G_p
best explicit Q6.398402. **H3 route dead for all constants** via Phase6
exact U1=4.0628815876049171,U2=4.0122175913084609 and α≥21:
C≥21/U2²=1.304518790972>θ(Q)/4 and Cρ₂(Q)≥21/U2=5.234013241329>θ(Q);
universal finite H3 open. One-way `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not
established.

## Deliverables

Root: `PHASE9_RESULTS.md`,`BLOCKER.md`,`LEDGER.md`,`ROSTER.json`,
`POD_REPORT.md/json`; members c7-pod-l,c7-l-w1…w5: README, submission,
scripts, outputs. No binaries/pycache/scratch.

## Status

Phase9 complete at lead deadline. **Exact finite `α(Q²)=21` proved**
(Pod V audit CONFIRMED). **Asymptotic:** theta-
tightness/`Θ(Q)=θ(Q)` open; corridor unchanged; no finite-only Θ claim.
