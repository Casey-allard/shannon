# c7-v-w3 — Phase-8 independent adversarial audit: Pod L exact α(Q²) + Pod S u1-face entropy-floor / weak-TRMI / closure

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-91`.
**Write scope:** `runs/phase8/pod_v_verify/c7-v-w3/` only (phase0–7 read-only). **Env:** pinned Python.

## Final status at lead close
Audited Pod L phase-8 outputs and Pod S phase-8 entropy-floor/weak-TRMI outputs (no root PHASE8_RESULTS yet at close). Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.

### Pod L — `21 ≤ α(Q²) ≤ 22`, exact OPEN; no 22-set; NO upper21 proof
- Canonical known union **90 Aut-orbits**, raw orbit images **23912**, all known lifts UNSAT; w5 verifies all171 phase7 collected patterns lie in raw90 images; canonical90 orbit-closed over known patterns only.
- w5 phase8 SA: 914 chains / 2,237,132 steps, best penalty0 only known feasible patterns, **0 new feasible**, found_sat false; 5 MILP random samples all known90 UNSAT.
- Lead SA 10.22M steps, bestP0, `sa_new`/`sa_new2` empty. w3 C++ BB scripts no completed output/cert. w4 `m0eq1_test.json`/`split_k.json`: `kTimeLimit`, recorded `found_m`/`m` **all-zero (sum0)** — invalid artifacts, not orbits; no MILP infeasible/status2; no `M22_FOUND`.
- Bounds remain `[21,22]`; Phase-4 upper22 chain and lower21-set independently valid. θ-tightness/fractional Haemers unchanged; phase6 exact H3 U1/U2 stand (C≥1.30451879>θ/4; F2 n=1 route dead; H3 open).

### Pod S — u1-face entropy floor / weak-TRMI / closure
- **Proved analytic:** for all p∈P_n=ker R_n∩Δ, `W^⊗n p=θ^{-n}1`, W nonnegative diag1 ⇒ `p_x≤θ^{-n}` ⇒ `H(p)≥n lnθ` (1.19926n). Valid.
- **Target stronger floor** `H(p)≥(2/3)n ln7` (1.29727n) **UNPROVED** for general nonuniform face. w5 face cert PASS: n2 rows24 rank24 kernel25 affine24; n3 rows124 rank124 kernel219 affine218; lead n2 candidate H=2.901345664>target2.594546865 (Fourier residual2.9e-15, W err5.1e-16).
- Samples all above target: w2 n1 extreme H1.52764>1.29727; n2 300 LP minH2.90396>2.59455, max collision0.061334<0.07468; n3 120 vertices+descent bestH4.43484>3.89182; hyperplane equality3.89182. w3 n1 500 samples min1.52764; n2 1500 supports min2.846534; n3 30 samples min4.48258; hyperplane n3 exact floor; Rényi-2 n2 best norm²0.06317 vs target0.07468; pair-majorization bound0.0908>target insufficient. w4 n2 60 trials minH2.911296; n3 40 trials minH4.462745; Frank-Wolfe n3 hyperplane equality; max-atom/autocorr LPs give θ^{-n}>7^{-2n/3}; linear relaxations insufficient; missing lemma `||p||₂²≤7^{-2n/3}` open. Lead `n2_adaptive_best_s2.npy` not audited; no claim.
- **General weak-TRMI/closure remains OPEN:** phase7 uniform-code u1 subcase valid (rate≤1/3, R≥0.081726557>1/16, direct .093411); no extension to nonuniform u1 faces or s>u1 global minimizers; target floor unproved; no counterexample; no closure/Theta bound.

## Deliverables
- `submission.json` — 5 candidates, 6 errata/scope notes.
- `submission.md` — full report.
- `scripts/` — `audit_phase4_upper22.py`, `audit_p7_weak_trmi.py`, inherited H3 audit scripts, `build_submission.py`.
- `outputs/` — `audit_phase4_upper22.{json,out}`, `audit_p7_weak_trmi.{json,out}`, inherited H3 receipts, `phase8_pods_poll.log`.

**Bottom line:** Pod L no exact α, no upper21; known90 all UNSAT but w4 all-zero time-limit artifacts invalid; θ-tightness/H3 unchanged. Pod S proves only weaker analytic H≥nlnθ on u1 face; target entropy floor and general weak-TRMI/closure open; samples all above target, no counterexample. No complete proof; corridor unchanged.
