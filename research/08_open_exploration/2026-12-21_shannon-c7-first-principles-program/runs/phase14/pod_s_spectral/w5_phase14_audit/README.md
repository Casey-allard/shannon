# w5_phase14_audit — Phase 14 independent audit of Q_H=(1,1,2,3) m=4

**Worker:** `c7-s-w5` · **task-113** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase14/pod_s_spectral/w5_phase14_audit/`.

## Files
- `scripts/phase14_audit.py` — graph/witness/theta/product/lift audit; writes `outputs/verify_phase14_audit.json`.
- `outputs/phase14_audit.log`, `outputs/verify_phase14_audit.json`.

## Certified results
- **Q_H verified:** independent reconstruction from H=(1,1,2,3), S=π(D4\{0}) gives 343 cosets, S size **80**, degree80, edges13720, symmetric/no loops; **exactly equals provided `A_E_1123.npy`**. Spectrum characters k∈H⊥ vs eigvalsh max diff `1.1e-13`; inertia (113,230,0), eigen min −17.2174396222.
- **θ(Q_H)=17.30745617218453** by Delsarte LP dual (target θ(C7)^4/7=17.307456172184565; diff −3.6e-14), matching earlier w5 m4 certification and w2; numerical LP (not exact algebraic cert).
- **α=15 witness:** `ind_E_1123_ils.npy`, length15, distinct/in-range, **0 conflicts**; exact α=15 cited from Phase12 Pod V (own HiGHS MILP kOptimal15, 78.3s, explicit15); w5 did not rerun MILP.
- **Product baseline 15×15=225 zero conflicts** in Q_H⊠Q_H verified directly (25200 pairs, 0 conflicts).
- **Lift to C7^8:** H∩D4={0} (verified 0 nonzero multiples in D4); preimage size **49·225=11025** independent by coset argument (adjacent lifts ⇒ images adjacent/equal; product independent ⇒ equal images; coordinate diffs in H∩D4={0} ⇒ same word).
- **w4 corrected:** current `01_theta_prime.json` gives θ=17.30745617218466, θ′=17.307456172184615, tight=true — consistent with our θ=17.30745617218453 within 1.3e-13. Stale huge-value error removed. **Only residual field bug:** S_size is still listed 81 although degree=80, N=343 and S must be80; do not use S_size field.
- **Row-fibre upper bounds from w1/w4:** no row-fibre LP/MILP output files present at audit time (only w4 buggy θ′ and w2 search script). Not audited; **no upper <225/≤225 claimed**. Generic upper: θ(Q_H²)=θ²=299.548 ⇒ α(Q_H²)≤299.
- **Workers:** w4 corrected theta output; `02_spectral_record.json` present; no w2/w3 Q_H² independent-set witness files or row-fibre outputs existed at this update (≥226/≥248 unverified). Audit `pass:true` after correction, core checks pass true; only S_size field discrepancy. No finite-only Θ claim.
