# w5_phase14_audit — Phase 14 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-113** · **tree-6be26c8968d658d3**
**Status:** complete core certification; audit `pass:true` after w4 theta correction; only S_size field discrepancy; row-fibre/Q² worker outputs still absent. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase14_audit.py`, outputs `phase14_audit.log`, `verify_phase14_audit.json`.

## Certified
- **Q_H=(1,1,2,3):** reconstructed from H,S: 343 cosets, S distinct=80, degree80, edges13720, symmetric/no loops; **equals `A_E_1123.npy` exactly**; character spectrum vs eigvalsh diff 1.1e-13; inertia (113,230,0), λmin −17.2174396222.
- **θ(Q_H)=17.30745617218453** (Delsarte LP dual; target 17.307456172184565; diff −3.6e-14), matches prior w5 m4 cert/w2; numerical LP not exact cert.
- **α=15 witness:** `ind_E_1123_ils.npy` length15 distinct 0 conflicts. Exact α=15 cited from Phase12 Pod V (HiGHS MILP kOptimal15 78.3s explicit15); w5 did not rerun MILP.
- **15×15 product in Q_H²:** size225, 25200 pairs, **0 conflicts**.
- **Lift C7^8:** H∩D4={0} verified; preimage size **11025** independent via coset argument (adjacent lifts ⇒ images adjacent/equal; product independent ⇒ equal images; H∩D4=0 ⇒ same word).
- **w4 corrected:** current `01_theta_prime.json`: θ=17.30745617218466, θ′=17.307456172184615, tight=true; matches our θ within 1.3e-13. Stale huge-value error removed. **S_size field still wrong (81 vs should-be80)**; flagged only.
- **Row-fibre upper bounds (w1/w4):** no row-fibre LP/MILP outputs present at audit time; not audited; no upper <225/≤225 claimed. Generic θ(Q_H²)=θ²=299.548 ⇒ α(Q_H²)≤299.
- **Q_H² witness files (w2/w3):** only w4 buggy json + w2 search_lib.py present; no ≥226/≥248 code witness files existed to verify.
- Audit pass true after correction; core checks pass; S_size field discrepancy only. No finite-only Θ claim.
