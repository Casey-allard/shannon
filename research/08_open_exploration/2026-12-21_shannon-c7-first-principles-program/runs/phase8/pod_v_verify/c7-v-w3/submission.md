# c7-v-w3 — Phase-8 independent adversarial audit: Pod L exact α(Q²) and Pod S u1-face entropy-floor / weak-TRMI / closure claims

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-91`
**Write scope:** `runs/phase8/pod_v_verify/c7-v-w3/` only; phase0–7 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 6 errata/scope notes.

> ## FINAL ANSWER (at lead close)
> **No complete proof; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
>
> **Pod L:** rigorous finite bounds remain **`21 <= alpha(Q^2) <= 22`; exact value OPEN in `{21,22}`; no 22-set; no upper-21 proof/completed exhaustive enumeration.** Canonical known union **90 Aut-orbits** (raw orbit images 23912), all known lifts UNSAT. Phase-8 w5 SA 2.24M steps found 0 new feasible patterns; 5 MILP samples all known/UNSAT. **w4 `m0eq1_test.json` / `split_k.json` recorded all-zero `found_m`/`m` on `kTimeLimit`; invalid artifacts, NOT feasible orbits.** No MILP reached infeasibility/status2. θ-tightness/fractional Haemers unchanged.
>
> **Pod S:** analytic lower bound **`H(p) >= n ln theta`** is valid for all `p in P_n=ker R_n∩Delta` via `p_x <= theta^{-n}`. This is weaker than the target **`H(p) >= (2/3)n ln7`** (per-coordinate 1.19926n vs 1.29727n), which remains **UNPROVED** for general nonuniform u1-face points. All sampled/structured candidates satisfy the target: hyperplane n3 equality `ln49=(2/3)3ln7`; lead n2 `H=2.9013>2.5945`; w2 n2 min2.90396, n3 best4.43484>3.89182; w3 n2 1500 samples min2.84653>2.5945, n1 min1.5275>1.2973; w4 n2 60 trials min2.9113; n2 max collision0.06133<target0.07468. **No counterexample; samples not exhaustive.** General weak-TRMI/entropy floor/closure remains OPEN; no all-n Theta bound.

## 1. Pod L verdicts

| id | claim | verdict |
|---|---|---|
| P8-L1 | Phase-8 known union90 size-22 Aut-orbits, all lifts UNSAT; resumed searches didn't exhaust | **OPEN / INCOMPLETE**. w5 `p8_summary`: lead `known_union_all`90 orbits raw Aut images23912; all171 phase7 collected patterns lie in raw images (171/171 covered), so canonical90 orbit-closed over known patterns; SA 914 chains/2,237,132 steps best penalty0 only known feasible patterns, 0 new feasible, found_sat false; 5 MILP random-objective samples all known90 exhaustively UNSAT (nodes23..55505). Lead `sa_log`/`sa_log2`: 10.22M steps, bestP0, `sa_new`/`sa_new2` empty lines0. w3 C++ BB scripts (`binary_bb/m22_bb`) no completed output/cert. w4 `01_m0eq1_test`/`02_split_k`: HiGHS `kTimeLimit`; `found_m`/`m` arrays all-zero (sum0) — **invalid artifacts**, not feasible orbits; no MILP infeasible/status2. No `M22_FOUND`/22-set. |
| P8-L2 | w5 exact orbit closure over known patterns + negative SA; w2 summary values | **VALID PARTIAL / NEGATIVE**. Known-set closure (171/171 in raw90 images) exact; SA heuristic only (not proof of no new orbits). w2 `phase8_summary`: θ(Q)=5.216754752740535, θ(Q²)=27.21453015, α∈[21,22], H3 exact U1/U2 `C>=21/U2²=1.30451879097>theta/4`, `Cρ₂(Q)>=21/U2=5.234013>theta` so H3⇒F2<theta dead; θ(G′) SDP unsolved; fractional Haemers `[√21,6.125]`; no new strict multiplicative functional. H3 constant open. |
| P8-L3 | Carried α bounds and H3 certificates | **VALID CARRIED**. Phase-4 upper22 chain independently re-audited: ILP23, m0≥2 max22⇒0/1, orbit147, hom UNSAT23; lower21-set exact ⇒ `21≤α(Q²)≤22`. Phase-6 exact `ρ₂(Q)` U1/U2 rational certificates PD all25 blocks/arithmetic independently verified; F2 n=1 route dead for every H3 constant; H3 open. No phase-8 improvement; no corridor movement. |

## 2. Pod S phase-8 entropy-floor / weak-TRMI / closure verdicts

| id | claim | verdict |
|---|---|---|
| P8-S1 | u1 face `P_n=ker R_n∩Delta`; analytic `H>=n ln theta`; target `H>=(2/3)n ln7` verified on samples, unproved general; no counterexample | **PARTIAL PROVED (weaker floor) + OPEN TARGET**. Proof checked: p∈P_n ⇒ `W^⊗n p=theta^{-n}1`; W nonnegative diagonal1 ⇒ `(W^⊗n p)_x>=p_x` ⇒ `p_x<=theta^{-n}`; `H>=-ln max p>=n ln theta`. Valid. w5 `face_cert` PASS: n2 rows24 rank24 kernel dim25 affine dim24; n3 rows124 rank124 kernel dim219 affine dim218; `P_n=ker R_n∩Delta`; lead n2 candidate `H=2.901345664>2.594546865`, Fourier residual2.9e-15, W err5.1e-16; w5 explicitly says target unproved general/nonuniform and only lead npy existed at audit. w2: n1 extreme H1.5276>1.2973; n2 300 LP+descent min2.90396>2.59455, max collision0.061334<0.07468; n3 120 vertices+descent bestH4.43484>3.89182; hyperplane equality3.89182. w3: n1 500 samples minH1.52764>1.29727; n2 1500 supports minH2.846534>2.59455; n3 30 samples minH4.48258>3.89182; hyperplane n3 exact floor; w3 Rényi-2 n2 best norm²0.06317>target collision0.07468, n3 hyperplane equality1/49; pair-majorization bound0.0908>target insufficient. w4 `01_face_vertex_search`: n2 60 trials minH2.911296; n3 40 trials minH4.462745; Frank-Wolfe n3 finds hyperplane H3.89182 equality; `02_collision_relaxations`: max-atom/autocorrelation LPs give θ^{-n} >7^{-2n/3}, gap e.g. n1 .3014>.2733; linear relaxations insufficient; missing lemma `||p||₂²<=7^{-2n/3}` open. lead `n2_adaptive_best_s2.npy` not audited by w5/me; no claim. |
| P8-S2 | General weak-TRMI(β) on [u1,3/5] for all global minimizers / closure | **OPEN / CONDITIONAL**. Phase-7 uniform-code u1 subcase valid (hit-code rate≤1/3 ⇒ R≥0.081726557>1/16; direct .093411). Phase8 does not extend to nonuniform u1 faces or s>u1 global minimizers; target entropy floor H≥(2/3)nln7 open; s>u1 global minimizers not in ker R_n; entropy floor fails at s=.7 crystals outside window. w4 says missing lemma proves/refutes `||p||₂²<=7^{-2n/3}`; no proof/counterexample; no closure proof; no finite-only Θ claim. |

## 3. Independent receipts in `outputs/`
- `audit_phase4_upper22.{json,out}` — rigorous upper22/lower21 chain re-audit.
- `audit_p7_weak_trmi.{json,out}` — phase7 hit-code/weak-TRMI constants/direct-code verification.
- Inherited `audit_h3_rigorous_cert`, `audit_h3_w4_rigorous_cert` — exact U1/U2 PD/arithmetic.
- `phase8_pods_poll.log`.

## 4. Errata / scope notes
1. **w4 all-zero artifacts**: `m0eq1_test.json` `found_m` and `split_k.json` `m` are all zeros (sum0) on `kTimeLimit`; not feasible orbits/patterns. Ignore for orbit counts/evidence; no new orbit found.
2. **w3 C++ BB/lead SA not proof**: no completed BB certificate/output at close; SA 10M+ steps bestP0 and empty `sa_new`; heuristic only. known90 all lift UNSAT but enumeration incomplete; bounds `[21,22]`, no upper21.
3. **Target entropy floor unproved**: analytic `H>=n lnθ` (1.199n) weaker than target `(2/3)ln7` per n (1.297n); samples n1 min1.5276,n2 min2.8465,n3 min4.4348/hyperplane equality3.8918 all above; no counterexample; not exhaustive. w4 linear relaxations fail (θ^{-n}>target); missing nonlinear lemma unproved.
4. **lead adaptive npy / w4 certs**: lead `n2_adaptive_best_s2.npy` not audited; w4 outputs are search/relaxation probes, no entropy-floor certificate or counterexample; no claims promoted.
5. **Carried H3**: exact U1/U2 stand from phase6; any H3 constant C≥1.30451879>θ/4; F2 n=1 route dead; H3 constant open.
6. **No closure/Theta bound**: no general weak-TRMI/closure proof; no finite-level Θ(C7) claim; corridor unchanged.

## 5. Bottom line
Pod L: known90 orbits all lift UNSAT, no new feasible patterns in phase8 SA/MILP samples, w4 all-zero time-limit artifacts invalid; no upper21 proof; bounds `[21,22]`, no 22-set; θ-tightness/fractional Haemers unchanged. Pod S: analytic `H>=n lnθ` on all u1 face proved; target `H>=(2/3)n ln7` unproved and no counterexample in extensive samples; general weak-TRMI/closure open; no Θ(C7) improvement. No complete proof.
