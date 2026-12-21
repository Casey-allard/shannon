# c7-pod-a (lead) — Nonconic algebraic/combinatorial invariants for Θ(C₇)

**Agent:** `c7-pod-a` (lead, Pod A) · tree-6be26c8968d658d3 · shared task-50
**Scope:** coordinate Pod A, develop the lead candidate object, independent calibration,
and integrate the five worker reports into the pod-level OBJECT/CALIBRATION/BLOCKER/LEDGER.

## Bottom line

- **Lead object L1 — box-secant capacity.** Start from the PSD sign-rank
  `r_+(G) = min{rank X : X ⪰ 0, X_ii>0, X_ij<0 for every non-edge ij}` and
  `Φ_box(G)=1+r_+(G)`.
  Proved: `α(G) ≤ 1+r_+(G)` (PSD matrix with strictly negative off-diagonals has
  nullity ≤1 by Perron–Frobenius on `I−B`). Exact: `r_+(C5)=r_+(C7)=2` via regular
  polygons (non-edge graph contains an odd cycle ⇒ no rank-1 fit), so
  `Φ_box(C5)=Φ_box(C7)=3`.
  **Failure of submultiplicativity:** `r_+(C7²) ≥ α(C7²)−1 = 9 > 2² = r_+(C7)²`
  and even `1+r_+(C7²) ≥ 10 > 3² = (1+r_+(C7))²`. Hence `Φ_box` is not an all-n
  invariant.
  **New asymptotic closure:** `Θ_box(G) = liminf_n (1+r_+(G^{⊠n}))^{1/n}`.
  Since `α(H) ≤ 1+r_+(H)` termwise, `Θ_box(G) ≥ Θ(G)` for every graph `G`.
  Finite calibrations (all below): `Φ_box(C7²) ≤ 11` (verified rank-10 PSD sign
  witness), so `Θ_box(C7) ≤?` NO — the only rigorous finite statement is
  `(1+r_+(C7²))^{1/2} ≤ √11 = 3.3166247903554 < θ(C7) = 3.3176672073941`,
  a **finite-level** beat with gap `1.0424e-3`. At n=3 the prior rank-41 block
  witness gives only `42^{1/3}=3.4760 > θ`. The asymptotic value `Θ_box(C7)` is
  open; no all-n power-law bound on `r_+` is known.
- **Integer obstruction (meta).** Any integer-valued invariant `F` with `F≥α`
  satisfies `F(C7)≥4>θ(C7)` (since `α(C7)=3`). Thus any sub-θ candidate on C7
  must be genuinely fractional/irrational. Same on C5: integer-valued `F≥α=2`
  either is 2<√5=Θ(C5) (invalid) or ≥3>√5.
- **Sign-restricted theta collapse.** Adding `X_ij≥0` on non-edges to the theta
  SDP (Schrijver-type sign pattern) leaves the optimum unchanged on C5, C7, G27:
  CLARABEL gives `2.2360679775`, `3.3176672081`, `9.0000000002` (all θ-tight);
  the opposite sign `X_ij≤0` collapses to 1. Sign constraints inside the θ cone
  do not separate C7.
- **PSD min-rank calibration.** `R_PSD(G)=min{rank X: X⪰0, X_ii>0, X_ij=0 for
  non-edges}` satisfies `α≤R_PSD` and is submultiplicative under ⊠ (tensor
  product). Numerical calibration: `R_PSD(C5)=3`, `R_PSD(C7)=4` (rank-3
  orthogonal-representation least-squares residual ≥0.2525; rank 4 feasible to
  1.5e-8). Both are integer and exceed θ, illustrating the integer obstruction;
  its fractional relaxation is not a new value and the R_PSD hierarchy cannot
  beat θ at C7.

## Files / reproduce

- `scripts/lead_calibration.py` → `outputs/lead_calibration.json`
  (exact MILP α for C5, C5², C7, C7²; θ SDP values; sign-restricted θ probe;
  polygon sign-rank witnesses; G27 rank-7 check). Note: C7³ MILP hit its time
  limit at incumbent 33 only; α(C7³)=33 is cited from prior certified work, not
  reproved here.
- `scripts/probe_theta_sign_variants.py` → `outputs/probe_theta_sign_variants.json`
  (first sign probe; the corrected zero-on-edges version is in lead_calibration).
- `scripts/lead_boxsecant.py` → `outputs/lead_boxsecant.json` (re-verifies the
  read-only Track H rank-10 witness: λ_min=−2.66e-15, rank 10, max non-edge dot
  −0.016348579, all 637 non-edge entries strictly negative; finite box table).

All runs: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.
