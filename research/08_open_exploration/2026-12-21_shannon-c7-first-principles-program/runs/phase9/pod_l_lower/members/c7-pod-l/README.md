# c7-pod-l — Phase 9 lead member: EXACT `α(Q²)=21` proved (computer-assisted)

**Role:** lead `c7-pod-l` (same 6 roster: lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-94` (`solve-p9-l`).
**Phase-9 dir:** `runs/phase9/pod_l_lower/`.

## Result

**`α(Q²)=21` EXACTLY** (equivalently `α(G′)=20`), computer-assisted with
independent checks; Pod V independently CONFIRMED the w1 binary certificate and max_a=3 (c7-v-w1 audit: own binary a0 MILP kInfeasible430.40s nodes16511 has_x false, own6763 cuts; own max-a kOptimal max_a=3 60.88s).
No finite-only Θ claim: `Θ(Q)=θ(Q)` remains open; corridor unchanged.

### Proof chain

1. **No unknown patterns with `a=1,2,3`** (Phase 8, lead; audited w4):
   write `a=#rows with m_x=2`; known90 orbits have a=0:84,a=1:3,a=2:1,a=3:2.
   For a≥1 translate a doubled row to0 and fix W={m=2} up to
   Stab_Aut(Q)(0) (order6); reduce to 49-binary `u=[m≥1]`, Σu=22−a, clique
   rows `Σ_{i∈C}u_i≤4−|W∩C|`, sparse no-good cuts on known same-a images.
   a=1:1 W-rep/15 cuts; a=2:10 W-reps; a=3:198 W-reps — **all HiGHS
   kInfeasible** (a=3 total10.8s). Files
   `runs/phase8/pod_l_lower/members/c7-pod-l/outputs/fixedW_a{1,2,3}.json`.
2. **`a≥4` infeasible** (w3 Phase9, independently reproduced by lead):
   model u,w binary, m=u+w, w≤u, Σm=22, all1379 clique rows≤4, maximize
   `Σw=a`. w3: HiGHS **kOptimal, max a=3**, 84.9s, valid witness16 ones+3 twos
   (`members/c7-l-w3/outputs/max_twos_milp.json`). Lead independent rebuild:
   **kOptimal max_a=3**, 91.7s, histogram `{0:30,1:16,2:3}`
   (`outputs/verify_max_a.json`, `verify_max_a.log`). Hence no size-22
   row-fibre pattern has a≥4.
3. **No binary pattern (`a=0`) outside the 84 known binary orbits** (w1
   Phase9, key certificate):
   - Normalization: for binary size-22 support U, |U|=22 is not divisible
     by7, so U is not invariant under the translation e1=(0,1); hence there
     exists x∈U with x+e1∉U. Translating x→0 gives **u0=1,u1=0** WLOG
     (vertex1=(0,1)).
   - Model: 49 binary vars u, 1379 clique rows Σ_{C}u≤4, Σu=22, u0=1,u1=0,
     and sparse no-good cuts `Σ_{i∈S}u_i≤21` for every known84-binary-orbit
     image S satisfying u0=1,u1=0: **6763 cuts** (lead independently computed
     the same6763 from own Aut(Q) order294).
   - **HiGHS returned `HighsModelStatus.kInfeasible`, time247.4s,
     nodes18038, primal_status0, has_x false** (8 threads, heuristics0,
     presolve/symmetry on): `members/c7-l-w1/outputs/p9_result.json`,
     `p9_log.txt`, `scripts/p9_binary_proof.py`. No binary support outside
     the known84 binary orbits.
4. Therefore **only the known90 size-22 row-fibre patterns exist**.
5. **All 90 known orbits lift UNSAT**: verified in prior phases, independently
   by w3 Phase7 (all90, max153 nodes) and w5 (171 collected patterns,
   exhaustive AC-3+MRV,335,601 nodes, all UNSAT). Hence **no size-22
   independent set in Q² exists**: `α(Q²)≤21`.
6. **Lower bound:** Phase-3 verified 21-point independent set (w1
   `q2_ils_cpp.json`; 210 pairs,0 conflicts; lead/w4/PodV verified) gives
   `α(Q²)≥21`. Therefore **`α(Q²)=21` EXACTLY**.

### Lead's own Phase-9 checks

- Independently reproduced **max a=3 optimal** (91.7s; witness histogram
  16 ones+3 twos) — confirms a≥4 infeasible.
- Independently computed 6763 normalized binary cuts from own Aut(Q)
  (`outputs/cut_stats_u0u1.json`); own binary MILP timed out at85s under
  contention, w1's 8-thread heur0 run completed kInfeasible in247.4s.
- No new pattern/orbit; no22-set.

### Consequences (finite only; no finite-only Θ claim)

- `α(Q²)=21`, `α(G′)=20`; `Θ(Q)≥√21=4.582575695` unchanged (the verified
  21-set already gave this); lift **1029 words in C7⁶**, rate
  `1029^{1/6}=3.1773805237`; `α(Q³)≥84`, `α(Q⁴)≥441`;
  `δ₂≥1−21/27.214530150240957=0.2283533875`; `φ₂` finite bound unchanged.
- `Θ(Q)=θ(Q)=5.216754752740535` remains OPEN; `θ(Q²)=27.21453015`; exact
  α=21 is a **finite** separation (`α(Q²)<θ(Q²)`), not asymptotic.
  One-way conditional `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established.
- H3 route dead for all constants (Phase6 exact PSD U1,U2); universal
  finite H3 open; no new multiplicative upper<θ(Q); θ(G′) unsolved;
  fractional Haemers √21≤Θ(Q)≤H_f≤6.125; G_p best explicit Q6.398402.
- Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.

## Files

`scripts/{build_cuts.py,p9_binary.py,p8_fixedW.py,p8_binary.py,p9_binary_proof? (w1),...}`;
`outputs/{known_union_all.json,cuts_stats? cut_stats_u0u1.json,binary_u0u1_result.json,p9_binary_run.txt,verify_max_a.json,verify_max_a.log,known_canon.txt,cliques.txt,perms.txt,...}`.
All sources only; binaries deleted. w1 certificate under
`members/c7-l-w1/{scripts/p9_binary_proof.py,outputs/p9_result.json,p9_log.txt}`.

## Status

Phase 9: **`α(Q²)=21` exact** (computer-assisted proof chain; Pod V audit
requested). Exact value no longer open. Theta-tightness remains open; no
finite-only Θ claim.
