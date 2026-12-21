# qd-pod2 — Pod 2 lead (quantum alpha*(C7⊠²)=11 lower construction)

**Round-1 verdict: no m=11 zero-error entangled-assisted POVM/projective code was
constructed; no candidate reached residual `<1e-12`; no `povm_code` m=11
manifest was produced; no exact Q(zeta7) lift is applicable.  Bracket
`10 <= alpha*(C7⊠²) <= 11` is unchanged.**  All near-candidates are numerical
non-certificates.

- Tree/task: `tree-a7e8c2de89848c9d`, `task-36`; base commit `a5a45703`.
- Roster: **24** = lead `qd-pod2` + 23 direct workers `qd-p2-w01..w23`
  (`ROSTER.json`).  No backups, no additional spawns.  A harness restart occurred
  mid-Round-1; all 23 existing workers were re-engaged via `send_message` from
  their intact saved files — none was respawned.
- Write scope: only `runs/round1/pod2_quantum_lower/`.  No git, no installs,
  `CUDA_VISIBLE_DEVICES=""`, pinned python `-B -W error`; prior campaign read-only.

## Lead independent verification (scripts/lead_audit.py, lead_top_audit.py, assemble_pod_report.py)

### 1. Corrected site-dependent GNS `Gc`: formula audit (important)

The concrete prior construction (`PRIOR/agents/lq-p4l-w07/scripts/gns_r16.py`) is

```
Gc(i,u) = D^{-1/2} (E_r[newidx(i,u)]^T L0 E_r[newidx(i,u)]) D^{-1/2},
D = diag(top-r eigenvalues of the 540x540 M2), E_r = top-r eigenvectors of M2.
```

The brief's shorthand `invsqrt(E^T L0 E) E^T L0 E invsqrt(E^T L0 E)` read
literally is NOT this object: `E^T L0 E` is not diagonal (`max|E^T L0 E -
diag(lam)| = 0.9996`), and the literal conjugation equals the identity to
`7.45e-14`, giving the constant ensemble, not the 3.2636e-5 seed.  Lead
reconstruction of the concrete formula matches prior W07 `G_direct` and the
normalized report at machine precision:
`cross = 3.263580081073688e-5`, `min eig rho = 0.018807804604573583`,
`min eig beta = 2.5808558192359085e-6`, `sum = 2.32e-16`.

### 2. Prior "best polished" residuals are a trivial UNIFORM artifact

The prior Round-2 best `polished_d4/d5/d6` (2.5093447466420672e-6 at r=36) and
`gns_norm_d{4,5,6}` (`Gu`) are **exactly the uniform ensemble**
`beta_i^u = rho/49` for all i,u.  Lead check (`outputs/lead_uniform_check.json`):
max abs deviation from `rho/49` is `4.44e-14` (d4), `5.74e-16` (d5),
`3.47e-17` (d6); the residual is the algebraic identity
`||rho^2||_F / 2401 = sqrt(Tr rho^4)/2401`.  The uniform-family floor at rank r
is `1/(r^{3/2}*2401)`: r16 `6.507705e-6`, r25 `3.331945e-6`, r36 `1.928209e-6`,
r49 `1.214266e-6`.  `Gu` is the same site-constant object.  These are valid PSD
near-ensembles but carry no code structure (all messages/sites identical).

### 3. Genuine non-uniform leads and final numeric residuals

| candidate | r | residual_metric | min eig beta | uniform_dev (max) | note |
|---|---:|---:|---:|---:|---|
| prior `Gc` d=4 canonical | 16 | 3.263580e-5 | +2.58e-6 | 1.54e-3 | PSD, only raw canonical PSD Gc |
| w01 `Gc` d=5 raw | 25 | 1.676129e-5 | -2.76e-6 | 1.13e-3 | raw non-PSD |
| w01 `Gc` d=6 raw | 36 | 1.174309e-5 | -1.93e-6 | 1.47e-3 | raw non-PSD |
| w01 `Gc` d=7 raw | 49 | 7.136095e-6 | -6.05e-6 | 3.69e-3 | raw non-PSD |
| w01 `Gc` d=8 raw | 64 | 4.257096e-6 | -4.63e-6 | 2.85e-3 | raw non-PSD |
| w01 `Gc` d=9 raw | 81 | 3.710923e-6 | -5.33e-6 | 3.18e-3 | summary only |
| w01 `Gc` d=10 raw | 100 | 2.504094e-6 | -4.31e-6 | 2.60e-3 | summary only |
| w01 `Gc` d=11 raw | 121 | 1.934407e-6 | -4.05e-6 | 2.80e-3 | summary only |
| w01 `Gc` d=6 PGD2 | 36 | 2.736187e-6 | +1.01e-5 | 7.20e-4 | PSD, genuinely non-uniform |
| w01 cluster r=22 PGD2 | 22 | 4.789603e-6 | -1.08e-18 | non-uniform | PSD to roundoff |
| w03 `gc_d5_cont` | 25 | 3.732753e-6 | -1.08e-19 | 7.42e-4 | PSD to roundoff, weakly non-uniform |
| w03 `gc_d6_cont` | 36 | 2.124408e-6 | +8.00e-19 | 3.69e-4 | PSD to roundoff, weakly non-uniform |
| w02 RLBFGS d=5 | 25 | 3.933557e-6 | -5.01e-19 | 3.51e-4 | PSD roundoff, weakly non-uniform |
| w02 RLBFGS d=6 | 36 | 2.277418e-6 | -6.57e-19 | 2.32e-4 | PSD roundoff, weakly non-uniform |
| **w02 RLBFGS d=7/r=49** | 49 | **1.638785e-6** | -8.13e-19 | 3.07e-4 | **best numeric Pod-2 residual**, not a code |
| w03 `polished_d6` L-BFGS | 36 | 2.197035e-6 | +5.00e-13 | 2.89e-16 | **uniform artifact** |
| w02 RLBFGS d=4 | 16 | 6.507705e-6 | +1.28e-3 | 1.18e-10 | **uniform artifact** (`rho=I/16, beta=I/784`) |

- The raw high-dim `Gc` residual decreases monotonically with original d
  (`3.26e-5 -> 1.93e-6` at d=11/r=121) but **all r>=49 raw extractions are
  non-PSD** (min eig beta ~ `-4e-6..-6e-6`); no PSD witness.
- w02's uniform-direction analysis shows the weakly non-uniform d5/d6/d7
  RLBFGS bests are drifting toward the uniform floor (the feasible straight
  path to uniform decreases F monotonically), not settling at a distinct code
  minimum.  Even the best numeric residual `1.6388e-6` is ~`1.6e6 x` above
  the `1e-12` witness threshold and ~1.24x above the r49 uniform floor.
- Lead independent re-verification of all top candidates is in
  `outputs/lead_top_audit.json` (`verify_ensemble` metric, min eigen, uniform
  deviation, uniform-floor classification).

### 4. Exact covariant no-gos at d=7 (fresh, proved in-pod)

- **w07:** `u~u` forces `beta_i^u beta_j^u=0`, so at any site at most 7 PSD
  effects can be nonzero; full Z7² translation covariance is transitive on the
  49 sites, forcing every message nonzero at every site => `m<=7<11`.  For the
  projective Weyl rep `D_g ⊗ I_k` on `C^{7k}`, twirl + rank gives `m<=7` for
  every multiplicity k.  (Message-dependent unitaries/twisted cocycles allowed.)
- **w08:** with `beta_i^u = D_u B_i D_u^*`, same-site orthogonality gives
  `B_i B_j = 0`; the twirl `sum_u D_u B_i D_u^* = 7 Tr(B_i) I` plus `Tr rho=1`
  forces `rho=I/7`, `Tr B_i=1/49`, `sum_i rank(B_i)<=7`, hence `m<=7`.  This
  holds for general PSD beta, any rank per site.  Exact rank-count proof is the
  full-covariance certificate; the rank-1-dropped outer-product Gram SDP
  relaxation is optimal/loose.

### 5. Higher local dimension d=7..11 (rank-one frames / block frames)

- **w06** d=7 rank-one projective frames (104 runs): best residual
  `4.1649312786338989e-4 = 1/2401` (d7 complex/real); best Fo `8/49=0.1632653`
  at `d7c_pad_prior7`.  Also d5 best `4.5687e-4`, d6 best `4.4650e-4`; all far
  above prior unrestricted r5 `4.8617e-5`.  Fo minima match `(r+1)/r²` for
  r=5,6,7 (numerical structural hint only).
- **w14** general PSD block frames d=7,8, s=1..d (176 runs): best d=8,s=8
  `1.967222e-3` (Fo 0.14062546); best d=7,s=7 `2.921885e-3` (Fo 0.16326536).
  Increasing s=1→d reduces residual only 1.24% (d7) / 2.23% (d8): same basin,
  no floor lowering; ~40-60x worse than prior r5.
- **w09** d=8 projective/block-frame search: best **r=8 complex block-frame K=8**
  residual `2.840272e-5` (PSD, min eig beta `+2.048e-6`, sum `3.89e-16`);
  best rank-one frame `3.148924e-4`; prior r=5 embedding `4.741333e-5`;
  native r=7 K=4 `1.8255e-4`, r=6 K=3 `3.0890e-4`.
- **w10** d=9 search (162 arrays audited, 0 feasible): best search-optimised
  residual `1.543219e-5` = depolarising uniform floor `1/(49² r^{3/2})`; exact
  trivial uniform `beta=I_9/441, rho=I_9/9` residual `1.542567e-5`; best Fo
  `0.1236817` (K=1 rank-one frame) with residual `1.5987e-3`.
- **w11** d=10 search: best saved residual `3.758598e-4` (unoptimised complex
  rank-one partial-Fourier/clock-shift seed); best Fo `0.1100000` (harmonic-ETF
  rank-one) residual `1.0000e-3`; prior r=10 reference `1.490309e-5` not beaten.
- **w12** d=11 search (134 runs): best Fo-run residual `9.178597e-4` (K=1
  continuation); best residual overall `1.141613e-5` at K=11 is the analytic
  maximally-mixed `beta_i^u=(1/539)I_11` attractor (depolarised floor
  `sqrt(11)/(49·11)^2`), **not a code**; higher factor rank did not improve K=1.
- **w19** global multi-start screen (35 cells d=7..11, r=3..min(d,12); 709 Adam
  phases, 105 saved arrays, all re-audited 0 feasible): best official residual
  `1.141841e-5` at (d=11,r=11,K=11) from rank-11 compression of prior r36
  polished GNS (near-uniform basin, min eig beta `+1.84e-3`); best non-prior
  family `7.4038e-5` at (d=11,r=8,K=8).  No residual `<1e-12`.
- **w23** second-order Hessian/saddle analysis: projective-frame seeds d=7..10
  are local minima (lambda_min +1e-7..+3e-7); d=11,12 have negative curvature
  (saddles, lambda_min `-1.220e-4`, `-5.327e-5`), Newton-CG lowered Fo
  `0.104420->0.104308` (r11) and `0.097685->0.097486` (r12) but cross residual
  worsened (`1.414e-3->1.722e-3`, `1.874e-3->2.105e-3`).  In direct general-PSD
  beta space 13/13 seeds had nonnegative Hessian Ritz values (0 negative-curvature
  escapes).  Best saved residual unchanged `2.509345e-6` seed.

### 6. SDP / structural / exact arithmetic / controls

- **w15:** R1 HS-Gram m=11 optimal (feasible), m=12 infeasible; R2 valid
  actual-scale Gram feasible r=1..100; R3 d=7 Weyl-covariant level-1 Shor LP
  **infeasible** at m=11 (CLARABEL + SCS backup, margin `t*=8.722e-6`) —
  restricted covariant ansatz only, float receipts not an exact certificate;
  R4 nonlinear d=7 Weyl-covariant search best residual `6.49354e-5`.
- **w16:** support/rank inventory, algebra/commutant diagnostics (`w06`
  polished_d6 uniform has generator span dim 2; commutant dim 36).
- **w17:** pure-Python exact `Q(zeta7)` arithmetic + exact PSD/LDL + Boolean
  POVM verifier implemented and selftested; exact Weyl/stabilizer (56 MUB
  projectors) passed; 13 exact covariant-family tests: 6 PASS (m=1,2,3,10
  controls), 7 FAIL, **no exact m=11**; synthetic exact cyclotomic m=3,r=2
  control lifted with entry residual 0.0; prior gns_r36 residual 8.6006e-6
  fails `<1e-12`, `ready_for_m11_claim=false`.
- **w13** non-commuting projective reps / twisted covariance: rank-budget lemma
  `sum_i rank(beta_i^u) <= rank(rho) <= r` excludes m=11 transitive
  message-fixing covariant ensembles at r=7,8 (any r<=10); `H²(Z7²,U(1))=Z7`
  (flux 0 commuting, flux 1..6 Heisenberg with equivalent adjoint actions);
  `Aut(C7⊠²)=Z7²⋊D8` (order 392); `G7=Z7²⋊C4` adjoint action non-commuting
  (commutant dim 13).  Best saved residual `2.2488515e-5` (r=7 G7
  Clifford-direct covariant search); r=7 Weyl-Heisenberg direct `8.2648e-5`;
  r=8 non-commuting monomial `2.9021e-4`; r=49 Weyl-Heisenberg adjoint
  rank-one `1.45964e-4` (m=10 calibration exact to 1.04e-17).  All PSD
  near-ensembles, not codes.
- **w18** homotopy/continuation: edge-weight homotopy from empty graph stalls
  at positive floors (squared-cross `G_w` best `5.140e-3` d7 stage1; trace
  penalty `Fo_w` best residual per d: d3 9.985e-2, d4 4.135e-2, d5 3.660e-2,
  d6 2.807e-2, d7 1.841e-2; add-message continuation d5 `1.3066e-3`, d7
  `6.6635e-4`).  Exact m=10 classical code calibration residual 0.0.
  Diagonal-in-rho-eigenbasis starts stay diagonal, where full-mask solutions
  force m<=alpha(C7⊠²)=10; rotated non-diagonal w=0 starts used.  Best
  residual `6.6635e-4` (d7 K=7 add-message), no `<1e-12`.
- **w04** alternating projections / Dykstra / Douglas-Rachford: small
  improvements at Gc seeds from AP-z eta=1 (r36 `1.06043e-5` from `1.17431e-5`,
  min eig beta `-9.33e-10`; r25 `1.54081e-5`; r16 `3.18889e-5`), DR-z r16
  `3.20203e-5`; prior d6 seed not improved (best `2.55065e-6`); hard support
  projection annihilated dense seeds; low-rank r=3..12 AP-z/DR-z worsened seeds.
- **w16** structural: `w06` polished_d6 has abelian generator span dim 2, rho
  rank 33 blocks, vertex rank sum 363 vs r=36; Gc r16 full rank noncommutative
  (commutant dim 1) but non-stationary (affine ratio 0.7508, conic 0.6917) and
  violates `R_Q>=0` on 49/49 cliques (min eig `-7.07e-3`); W05 r5 full rank,
  vertex rank sum 55 vs 5, near-abelian (commutator rel max 5.46e-10); Lovasz
  theta `11.006915724698`, rank(X_opt)=25; HS-Gram reduces to 20-var Fourier
  LP: feasible m=9,10,11, infeasible m=12,13.
- **w21** independent census (final): 608 m=11 ensembles audited (93 prior +
  515 other Pod-2 worker arrays from 876 `.npz`), **0 with all residuals
  <1e-12**, all `NOT_READY_RESIDUAL_GE_1e-12`.  Best genuinely non-uniform:
  w02 `rlbfgs_d7_r49_best.npz` `1.638784746466563e-6` (uniform_max_dev
  `1.2666e-3`, rho eigen spread `1.2368e-2`, rank-49 consistent).  34 exact
  uniform + 19 near-uniform artifacts flagged (prior polished_d6 uniform:
  residual `2.509345e-6 = ||rho^2||_F/2401`, max dev `7.87e-17`); 571/608 PSD
  within 1e-9; 31/608 rank-inconsistent for schema.  `common.verify_ensemble`
  cross-check 0 failures/0 flag disagreements.  Reproduced Pod-6 caveat
  (missing/null-data m11 manifest returns accepted=true from copied v1.1.0;
  Pod-2 `validate_manifest_data` rejects; 15 manifests scanned, 13 valid data
  blocks, **0 accepted**).
- **w22** read-only prior-art synthesis: map of prior residual ledger and
  closed mechanisms (Weyl-Heisenberg/Gabor common-covariance cap m<=r for
  r<=10; Aut(C7²) irreps {1,2,4,8}; HS-Gram m=11 feasible/m=12 infeasible;
  theta=theta'=11.006915699; commuting m<=10; rank-tight vertex theorem;
  full-rank-effect theta(G[U])<=39/4<10; alpha_q=10 excludes projective
  H=I/d m=11).  Own CLARABEL checks confirm HS-Gram m=10,11 optimal, m=12
  infeasible, theta(G[U])=9.7476824644, Hales strip masses
  `[3,3,3,3,3,2,3]`, D=49-4m (m=11 -> 5, m=12 -> 1).  Fresh directions listed
  (high-dim GNS extraction r=49..121 was executed by w01; block-frame K=r at
  r=9..11; symmetry-broken Weyl reps; structure-first Q(zeta7) constructions).
- **w20 (controls/verifier calibration):** two exact m=10 controls (rank-1
  classical and rank-7 commuting projective with `rho=I_7/7`) give independent
  `verify_ensemble` residual 0.0 and shared verifier exit 0, `ok=true`,
  `accepted=false`, `status=checked_noncertificate`.  Synthetic m=11
  near-candidates are rejected (exit 1): Gc r16 3.26358e-5 and W05 r5
  4.7421e-5 fail `orthogonality.confusable_pairs_zero`; polished_d6 2.5093e-6
  fails orthogonality and `rho.numeric_rank_equals_rank` (rank 33 vs 36).
  Verifier sha256 `da0a578a…a2764d`, selftest 64/64.
- **Pod-6 verifier caveat (relayed by root):** copied v1.1.0 can mark a
  `povm_code` manifest with `data` absent/null/`[]` as `accepted=true` with no
  arrays.  Pod 2 never treats bare `accepted=true` as evidence; any hypothetical
  survivor would carry full arrays/data dict/sha256 and independent checks plus
  an exact Q(zeta7) lift.  No survivor exists.

## Deliverables

- `ROSTER.json` (exactly 24 members), `POD_REPORT.md`, `POD_REPORT.json`.
- `agents/<agent>/` for lead and all 23 workers: `README.md`, `submission.json`,
  runnable `scripts/`, captured `outputs/` and arrays/logs.
- Lead artifacts: `agents/qd-pod2/outputs/{lead_audit.json, lead_uniform_check.json,
  lead_candidate_audit.json, lead_top_audit.json, lead_verifier_checks.log}` and
  `scripts/{lead_audit.py, lead_top_audit.py, assemble_pod_report.py}`.
