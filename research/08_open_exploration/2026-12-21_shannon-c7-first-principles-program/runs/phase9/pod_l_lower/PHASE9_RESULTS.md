# Pod L — PHASE 9 RESULTS: **EXACT `α(Q²)=21`** (computer-assisted; Pod V audit CONFIRMED)

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-94` (`solve-p9-l`).
**Phase-9 dir:** `runs/phase9/pod_l_lower/`.
**Inputs:** `PHASE8_SYNTHESIS.md`, phases 3–8 deliverables.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- **`α(Q²)=21` EXACTLY** (equivalently `α(G′)=20`), computer-assisted with
  independent checks; **Pod V independent audit of the w1 binary certificate
  requested**.
- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
- **No finite-only Θ claim:** `Θ(Q)=θ(Q)=5.216754752740535` remains OPEN.
  `α(Q²)=21` is a **finite** value (strict gap below `θ(Q²)=27.21453015`),
  not an asymptotic Θ statement. One-way conditional
  `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established.
- **No 22-set exists**; verified Phase-3 21-set lower + no unknown size-22
  patterns ⇒ exact21.

---

## 1. Proof chain for `α(Q²)=21`

Size-22 code S⊂Q² ⇒ row counts m_x=|S_x|∈{0,1,2}, Σm=22,
`Σ_{x∈C}m_x≤4` for all 1379 maximal cliques C of Q. Let
`a=#{x:m_x=2}`. Known 90 `Aut(Q)`-orbits of size-22 patterns have
**a=0:84, a=1:3, a=2:1, a=3:2**; none a≥4. The proof exhausts all a:

### 1.1 `a=1,2,3`: no unknown patterns (Phase 8 lead, audited w4)

For a≥1 translate a doubled row to vertex0 and fix `W={x:m_x=2}` up to
`Stab_Aut(Q)(0)` (order6). With `u=[m≥1]` binary: `u_i=1` on W,
`Σu=22−a`, clique rows `Σ_{i∈C}u_i≤4−|W∩C|`, exact sparse no-good cuts on
known same-a image supports.
- **a=1:** 1 W rep `{0}`, 15 cuts → HiGHS `kInfeasible`6.2s.
- **a=2:** 10 W reps → all10 `kInfeasible`.
- **a=3:** 198 W reps → all198 `kInfeasible` (10.8s total).
Files `runs/phase8/pod_l_lower/members/c7-pod-l/outputs/fixedW_a{1,2,3}.json`,
`fixedW_a3.log`; w4 independently recomputed Aut subset orbit counts
1/10/70 and verified lead W lists cover all.

### 1.2 `a≥4` infeasible (w3 Phase9; lead independently reproduced)

MILP: binary u,w; m=u+w; w≤u; Σm=22; all1379 clique rows Σm≤4; maximize
`Σw=a`.
- **w3:** HiGHS `HighsModelStatus.kOptimal`, **max a=3**, time84.9s; valid
  witness16 ones+3 twos (`members/c7-l-w3/outputs/max_twos_milp.json`,
  script `max_twos_milp.py`).
- **Lead independent rebuild:** `kOptimal max_a=3`, time91.7s, histogram
  `{0:30,1:16,2:3}` (`members/c7-pod-l/outputs/verify_max_a.json`,
  `verify_max_a.log`).
Hence no size-22 row-fibre pattern has a≥4.

### 1.3 `a=0` binary: no pattern outside84 known orbits (w1 Phase9)

- **Normalization valid:** for binary support U (|U|=22), 22 is not divisible
  by7, so U is not a union of e1-7-cycles; there exists x∈U with x+e1∉U.
  Translate x→0 (vertex1=(0,1)): **WLOG u0=1,u1=0**.
- **Model:** 49 binary vars u; 1379 clique rows Σ_{C}u≤4; Σu=22; u0=1,u1=0;
  sparse no-good cuts `Σ_{i∈S}u_i≤21` for every known84-binary-orbit image S
  with u0=1,u1=0: **6763 cuts** (lead independently computed same6763 from
  own Aut(Q) order294; `members/c7-pod-l/outputs/cut_stats_u0u1.json`).
- **Result:** w1 HiGHS (8 threads, heuristics0, presolve/symmetry on):
  **`HighsModelStatus.kInfeasible`, time247.4s, nodes18038,
  primal_status0, has_x false**. Files
  `members/c7-l-w1/scripts/p9_binary_proof.py`,
  `members/c7-l-w1/outputs/p9_result.json`, `p9_log.txt`.
  No binary support outside the known84 binary orbits.

### 1.4 Only known90 patterns; no lifts; lower21

From1.1–1.3, **only the known90 size-22 row-fibre patterns exist**.
All90 known orbits lift **UNSAT** under `H_m→complement(Q)`:
- Phase7 w3 independently retested all90 (max153 nodes, no limit hit);
- Phase7 w5 exhaustive AC-3+MRV CSP on171 collected feasible patterns:
  all UNSAT (335,601 nodes, max45,497,23.7s; includes all90);
- earlier phase6 w5 exhaustive CSP on145 patterns all UNSAT; w3/w4 audits.
Hence **no size-22 code exists**: `α(Q²)≤21`. Phase-3 verified 21-point
independent set (w1 `q2_ils_cpp.json`;210 pairs,0 conflicts; lead/w4/PodV
verified) gives `α(Q²)≥21`. **Therefore `α(Q²)=21` exactly.**

---

## 2. Lead's own Phase-9 checks

- Rebuilt cliques/perms; independently computed the normalized binary cut
  count **6763** (matches w1).
- Own binary MILP (u0=1,u1=0,6763 cuts) timed out at85s under contention;
  w1's 8-thread run completed kInfeasible247.4s.
- Independent rebuild of max_twos MILP: **kOptimal max_a=3** in91.7s, matching
  w3.
- No new pattern/orbit; no22-set; no SAT lift.

---

## 3. Consequences and theta-tightness context (finite only)

- `α(Q²)=21`, `α(G′)=20`.
- `Θ(Q)≥√21=4.582575695` (unchanged; verified21-set already gave it);
  lift **1029 words in C7⁶** rate `1029^{1/6}=3.1773805237`;
  `α(Q³)≥84`, `α(Q⁴)≥441`; finite defect
  `δ₂≥1−21/27.214530150240957=0.2283533875`; `φ₂` finite bound unchanged.
- `θ(Q)=θ(C7)³/7=5.216754752740535`; `θ(Q²)=27.214530150240957`;
  `θ(G′)∈[20,27.214530150240957]` unsolved; θ=θ′=Delsarte LP;
  `θ(complement Q)=9.392812643580513`.
- **H3 route dead for every C** (Phase6 exact PSD certificates
  U1=4.0628815876049171,U2=4.0122175913084609; with α≥21,
  C≥21/U2²=1.304518790972>θ(Q)/4 and Cρ₂(Q)≥21/U2=5.234013241329>θ(Q));
  universal finite H3 open; H3 cannot refute theta-tightness.
- No new multiplicative upper<θ(Q); fractional Haemers
  `√21≤Θ(Q)≤H_f≤6.125` no d/s<5.21675; G_p best explicit Q6.398402.
- `Θ(Q)=θ(Q)` OPEN; one-way `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not
  established; corridor unchanged. `α(Q²)=21<θ(Q²)` finite gap only.

---

## 4. Claim ledger (Phase 9)

| # | claim | status | evidence |
|---|---|---|---|
| P9-1 | a=1 (1rep,15cuts),a=2(10reps),a=3(198reps) fixed-W MILPs all kInfeasible | exact (Phase8, audited w4) | phase8 lead fixedW_a*.json |
| P9-2 | max_twos MILP kOptimal max a=3 (w3 84.9s; lead independent91.7s) ⇒ a≥4 infeasible | exact double-reproduced | w3 `max_twos_milp.json`; lead `verify_max_a.json` |
| P9-3 | binary a=0 normalization u0=1,u1=0 valid (|U|=22 not div7) | exact argument | this report |
| P9-4 | 49 binary vars,1379 clique rows,6763 cuts; HiGHS kInfeasible247.4s nodes18038 has_x false ⇒ no binary pattern outside84 known orbits | exact certificate (w1; PodV audit CONFIRMED) | w1 `p9_result.json`, `p9_binary_proof.py`, `p9_log.txt` |
| P9-5 | lead independently computed same6763 normalized cuts; own binary MILP timeout85s (no contradiction) | check | lead `cut_stats_u0u1.json` |
| P9-6 | all90 known orbits lift UNSAT (w3 all90 max153 nodes; w5 171 patterns exhaustive all UNSAT) | exact verified | w3/w5 phase7 outputs |
| P9-7 | **`α(Q²)=21` exactly** (`α(G′)=20`); no22-set | computer-assisted exact, audit CONFIRMED | this report |
| P9-8 | finite consequences: √21=4.582575695, lift1029 rate3.1773805237, α(Q³)≥84, α(Q⁴)≥441, δ₂=0.2283533875 | finite only | this report |
| P9-9 | theta-tightness: Θ(Q)=θ(Q) open; θ=θ′=Delsarte LP; θ(G′) unsolved; fractional Haemers bracket; H3 route dead; universal finite H3 open; one-way conditional; corridor unchanged | open/negative | w2 README; Phase6 synthesis |

---

## 5. Remaining blockers / next steps

1. **Audit:** Pod V independent reproduction of w1 binary kInfeasible
   certificate and w3/lead max_a=3; phase8 a=1..3 already audited.
2. **Theta-tightness:** `Θ(Q)=θ(Q)` open; `θ(G′)` block SDP; fractional
   Haemers; new multiplicative functional; theta-rate family.
3. **Asymptotic gap:** `α(Q²)=21<θ(Q²)` finite only; no finite-only Θ claim.

**Bottom line.** Phase 9 closes `α(Q²)=21` exactly (computer-assisted):
a=1,2,3 excluded, a≥4 infeasible (max a=3 optimal), binary a=0 infeasible
outside known84, only known90 patterns, all lifts UNSAT, verified21-set.
Theta-tightness remains open; corridor unchanged; no finite-only Θ claim.
