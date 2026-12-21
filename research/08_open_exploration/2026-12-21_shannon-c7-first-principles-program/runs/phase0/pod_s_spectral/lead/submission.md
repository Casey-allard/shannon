# Pod S lead submission — `c7-pod-s`

## What the lead did / contributed

1. Read the campaign `DIAGNOSIS.md`, `PLAN.md`, `README.md`, repo
   `PLAN.md`/`HANDOFF.md`/`memory/WORKING_STATE.md`, Step-21 `spectral_synth`
   (S1/S4/known-points), Step-19 D2/letter material, and W-01; claimed shared
   task-46; spawned exactly five direct workers `c7-s-w1..w5` in one batch with
   disjoint scopes under `runs/phase0/pod_s_spectral/`.
2. Wrote `ROSTER.json`; defined the pod synthesis and top-level deliverables
   `OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`, `POD_REPORT.md/json`.
3. Lead probes:
   - **W32.3 window arithmetic** (`scripts/window_exact.py`,
     `outputs/window_exact.json`): high-precision cubic root
     `θ(C7)=3.3176672073940953927…`, product identity
     `θ(C7)θ(C7bar)=7`, G1-tight window sample table; confirms window nonempty
     down to `Θ_lo=3.2588407547` (lower ends `7/x=2.148003…<√5=2.236068…`).
   - **Killed probe `φ_t(G)=1/min_{x∈Δ}x^T(I+tA_G)x`** (`scripts/test_qt.py`,
     `outputs/test_qt_outputs.json`): single-letter values can fall below the
     certified floor (`t=0.6`: `φ(C7)=101/31=3.2580645<Θ_lo`), submultiplicativity
     fails at `t=0.75` (`φ(C5²)=5>φ(C5)²=4.5918`); it is the `n=1` member
     `m_1(s)` of Track-33 `m_n(s)`, whose Fekete limit is Pod E's C1–SP–G2
     architecture, not a new spectral point. Also refuted as a spectral point by
     `P6≤K̄3` monotonicity (`φ(P6)=201/61>3`).
   - **Killed probe leaky theta corner `C_ε`** (`scripts/leak_corner.py`):
     constant non-edge Gram leak `ε>0` gives C5 symmetric radius
     `(√5+2.764ε)/5`, hence `f(C5)<√5` for every `ε>0` (over-kills C5/G1).
4. **Audit finding:** the recorded "strict weighted-C5 gap ⇒ Θ(C7)<θ"
   implication is not established as written; the Step-19 letter inequality
   (`Θ(C7)^5 ≥ Θ_w(H6)`) and Thm D2 (`Θ_w(P*) ≤ Θ_w(H6) ≤ 322+Θ_w(Q)`) put the
   weighted-pentagon capacities on the lower-bound side, and the synthesis
   lines assert the reverse. Reported to root, which acknowledged it and is
   notifying the other pods; recorded in `BLOCKER.md` §A and `LEDGER.md` S0.
5. Synthesized the five worker reports into `OBJECT.md` (main formal candidate
   `F_2`, the Fekete/asymptotic-spectrum closure of level-2 Lasserre), the
   calibration table (`CALIBRATION.md`), the blockers (`BLOCKER.md`), and the
   full status ledger (`LEDGER.md`).

## Bottom line

- No all-n upper bound below `θ(C7)` was obtained; the corridor
  `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954` is unchanged.
- One new formal candidate object with proved closure theorem and exact missing
  lemma: `F_2(G)=lim_n ρ_2(G^{⊠n})^{1/n}` (object in `OBJECT.md`; blocker
  `BLOCKER.md` §B.1). It is a new mechanism (Fekete closure of a non-multiplicative
  SOS bound) but the recorded finite-level values + the C5²-forced constant
  `C≥5/4` make a strict drop open and plausibly θ-tight.
- One new proved collapse theorem: the two-replica/mixed-entangled test-state
  entropy functional collapses exactly to Marton's `λ(C5,P)` (Theorem W3-1,
  w3). New exact collapses: free-skew-field rank `H_nc=H` ordinary minrank (w4);
  angle-threshold/leaky corners over-kill C5 (w2/lead); power projection fails
  C5; Rényi corner fails (C3).
- One new exact structural item: integer rank-10 certificate for
  `Φ_Box(C7²)≤11` and exact `Φ_Box(C7²)∈[10,11]`, `Φ_Box(C7²)≥10>9=Φ_Box(C7)²`
  nonmultiplicativity; conditional `1+r_+(C7^{2k})≤11^k ⇒ Θ(C7)≤√11<θ`
  recorded as conditional lead only (w4).
- Audit: weighted-C5 reduction needs repair (BLOCKER §A).

## Files

- Top level: `OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`,
  `ROSTER.json`, `POD_REPORT.md`, `POD_REPORT.json`, `README.md`.
- Lead: `lead/README.md`, `lead/submission.md`, `lead/scripts/{window_exact.py,
  test_qt.py,leak_corner.py}`, `lead/outputs/{window_exact.json,
  test_qt_outputs.json}`.
- Workers: `w1_weighted_c5/`, `w2_graphlimit_corner/`, `w3_entropy_type/`,
  `w4_beyond_closed/`, `w5_calibration/` (each with README/submission/scripts/outputs).
