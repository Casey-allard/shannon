# `lq-pod4-lower` — Lead, Lower half of Pod 4 (task-26, tree-cf3b9aaf4be9b9c1)

## Scope and bottom line

Mission: construct an exact 11-message zero-error entanglement-assisted POVM code on
`C7⊠²` (which would prove `alpha*(C7⊠²)=11`), or certify strong reasons it cannot
exist.  **No m=11 candidate was found** by the lead or (as of this writing) by the
11 workers; all numerical best residuals are far from zero.  The lower half searched
ranks `r=3..16` (local dimension `D=3..16`) with Riemannian/Adam frame methods, the
exact general-PSD block-frame ansatz, SDP probes, structured ansätze, low-rank global
searches, and obstruction analysis.  The corridor `10 <= alpha*(C7⊠²) <= 11` is
unchanged; every negative statement below is numerical/restricted evidence, not an
exclusion proof.

## Exact constraints (from first principles)

Full derivation in [`notes_exact_constraints.md`](notes_exact_constraints.md).  The
confusability graph `G=C7⊠²` has 49 vertices, closed neighbourhood 9, 441 ordered
confusable pairs, 196 edges.  The exact unrestricted ensemble is: finite `r >= 1`,
PSD `ρ` (r×r, Tr ρ=1), PSD `β_i^u` for `i=1..m`, `u ∈ V`, with

```
(S)  Σ_{u∈V} β_i^u = ρ                 for every i
(Z)  β_i^u β_j^v = 0                     for every i≠j and u≃v (u=v or edge).
```

It is equivalent to the POVM/effect form `A_i^u=ρ^{-1/2}β_i^uρ^{-1/2} >= 0`,
`Σ_u A_i^u=I`, `A_i^u ρ A_j^v=0` (via the square-root instrument
`β_i^u=ρ^{1/2}(A_i^u)^Tρ^{1/2}`).

**Exact general block-frame reformulation (lead).**  Decomposing every
`β_i^u = Σ_{k=1}^{r} w_{i,u,k}w_{i,u,k}^*` and stacking rows indexed `(u,k)` gives
`W_i ∈ C^{49r × r}` with `W_i^*W_i=ρ`.  After diagonalising `ρ=diag(λ²)` by a common
unitary, `W_i=Q_i diag(λ)` with `Q_i^*Q_i=I_r`, and (Z) is
`MK ∘ (W_i W_j^*) = 0` for `i≠j`, where `MK = M ⊗ ones(r,r)`.  **`K=r` rows per
site is a complete parametrisation of general PSD β; the baseline `K=1` search is a
strict restriction** (rank-one β per site is not WLOG).  Script:
[`scripts/lead_general_block_search.py`](scripts/lead_general_block_search.py).

## Lead numerical results

Outputs: [`outputs/lead_constraints_and_baseline.json`](outputs/lead_constraints_and_baseline.json),
[`outputs/lead_highrank_sweep.json`](outputs/lead_highrank_sweep.json),
[`outputs/general_block_r3_K3.json`](outputs/general_block_r3_K3.json),
[`outputs/general_block_r4_K4.json`](outputs/general_block_r4_K4.json),
[`outputs/general_block_r5_K5.json`](outputs/general_block_r5_K5.json).

- `alpha(C7⊠²)=10` reproduced by HiGHS MILP; independent set verified 0-conflict.
- m=10 calibration: feasible rank-one-per-site frames for r=3..8 with
  `Fo=0`, `sum_residual=0`, cross-product residual `0`, all PSD (`feasible_numeric_1e-12=true`).
- m=11 rank-one-per-site Adam sweep (500 steps, lr 0.01, complex+real, random+warm):
  best `Fo` by rank: r3 0.444714, r4 0.312552, r5 0.240308, r6 0.194684,
  r7 0.163663, r8 0.140700; high-rank cross-check r9 0.126291, r10 0.114141,
  r11 0.196121, r12 0.208184, r13 0.200418, r14 0.178393, r15 0.160071,
  r16 0.148377.  No run approaches zero.
- General block-frame `K=r` Adam (random complex init, 300 steps, lr 0.02):
  r3 `K=3` best Fo 0.785675; r4 `K=4` best Fo 0.596932; r5 `K=5` best Fo 0.498807;
  independent `verify_ensemble` residual metrics (`max` cross-product Frobenius)
  0.0873, 0.0387, 0.0222.  General PSD effects did not improve over K=1 in these
  starts; nonconvex local search, not an exclusion.

## Structural remarks (lead, see notes)

- **R1 (commuting strategies):** if all `β_i^u` are diagonal in one basis,
  `m <= α(C7⊠²)=10` in any dimension (reproof of baseline).
- **R2 (`r=11`, K=1, full support):** at every vertex the 11 unit vectors form an
  orthonormal basis; confusable neighbours force the bases to agree up to phases;
  connectedness makes the basis global; then `Σ_u β_i^u` is rank-one for each i and
  cannot equal the same ρ for 11 orthogonal directions.  So no full-support
  rank-one-per-site m=11 solution at r=11.
- **R3 (`r=10`, K=1, full support, exactly one missing message per vertex):** the
  missing-message index `c(u)` must be constant on connected `C7⊠²`, hence
  impossible for m=11.  (R2/R3 are being verified/extended by W09.)

## Independent audit of all workers' saved candidates (lead)

[`scripts/lead_candidate_audit.py`](scripts/lead_candidate_audit.py) scanned every
`.npz` under the 12 lower agent dirs (241 files), reconstructed beta ensembles from
135 `rho`+`betas` or W07 `Y`-factor files, and re-ran `common.verify_ensemble`.
**0 candidates are feasible at 1e-12.**  The smallest residual metrics are:
W05 `povm_5_cplx_best` (r=5 general POVM) 4.8617e-5, W05 `povm_5_real_best` 5.1176e-5,
W05 `povm_4_real_best` 6.4521e-5; W02 `pgd_r3_uniform_s0` 7.13995e-4 (general PSD
beta at r=3; independent `cross_product_fro_max`), W02 `pgd_r3_free_s0` 7.75233e-4;
W07 rank-one frame r=15 0.0841 (Fo) and PSD factor-rank s=2 r=9..12 cross residual
2.86e-4..4.95e-4.  These are **near-feasible numerical configurations, not codes or
certificates** — residual ~5e-5 is ~8 orders of magnitude above the 1e-12 threshold.
Full ledger: [`outputs/lead_candidate_audit.json`](outputs/lead_candidate_audit.json).

## Worker headline synthesis (all 11 direct workers complete)

- **W01** r=3..12 rank-one frame sweep, 148 runs, best Fo r3..12 = 0.44444, 0.31250,
  0.24018, 0.19445, 0.16328, 0.14073, 0.12346, 0.11000, 0.10442, 0.097685.
- **W02** exact general-PSD block-frame/AP/DR/PGD/Sinkhorn: PGD r=3 general-PSD
  near-feasible ensembles cross residual 7.14e-4 / 7.75e-4; K=r block frame no
  material improvement; no feasible point.
- **W03** HS-Gram SDP threshold m<=11 (equal to floor theta), m=12 infeasible;
  twirled-Shor relaxation trivial; block-frame engine validated 18/18.
- **W04** standalone exact verifier + rational/algebraic lift toolkit + shared
  Pod-6 `povm_code` packager; m=10 controls pass exactly; candidate audit found none.
- **W05** best general-POVM lower-rank candidates: r=5complex 4.86e-5, r=5real
  5.12e-5, r=4real 6.45e-5, r=3 9.62e-5, r=2 1.47e-4; exact P3 m=2 r=3 counterexample
  showing rank-one-per-site is strictly weaker than general PSD beta.
- **W06** structured translation/cyclic/sparse ansätze and lemmas L1-L3
  (m<=alpha=10 or m<=r); no witness.
- **W07** r=9..16 frame best Fo down to 0.08408 at r=15; PSD factor-rank s=2
  r=9..12 cross residual 2.86e-4..4.95e-4; verified r=11 full-support rigidity.
- **W08** 980 maximum independent sets (3 orbits, all dominating); classical-support
  saturation theorem for any rank/rho; commuting m<=10; MUB/Fourier no-go; best Fo 0.2905.
- **W09** proved rank-tight vertex theorem, full-rank-effect no-go via exact rational
  theta(G[U])<=39/4<10, r=1 no-go, r=2 two-vector subclass bound; strictness example;
  low-r numerics best Fo r2 0.7500, r3 0.4445, r4 0.3125.
- **W10** theta=theta'=11.0069156990 (CLARABEL 11.0069157247) does not exclude m=11;
  Aut order 392, 10-orbital Hecke algebra, clique localizer constraint; state-weighted
  single-POVM relaxation trivially feasible at m=11 and is not alpha*.
- **W11** 78 saved candidates all infeasible; 66 block-frame runs r=3..8 K=1..r:
  K>1 modestly improves K=1 (warm rel. +0.1%..+1.3%; random large improvements) but
  best Fo r3..8 = 0.44445, 0.31253, 0.24013, 0.19503, 0.16371, 0.14135; nonuniform rho
  drifts to uniform; homotopy m=10->11 has no zero crossing.

## Shared exact verifier control

`make_m10_control.py` builds a feasible m=10 β-ensemble (classical independent-set
rank-one frame, r=4) in the shared Pod-6 `povm_code` schema (note: shared verifier
`effects` = β ensemble with `Σ_u effects_i^u = ρ`, cross-products zero) and invokes
`checks/verify_lower_and_quantum.py`.  Result:
[`outputs/m10_control/verifier_report.json`](outputs/m10_control/verifier_report.json):
`ok=true`, `status=checked_noncertificate` (`povm_control`), all checks pass.

## Files

- `scripts/lead_constraints_and_baseline.py` — alpha/MILP, m10 calibration, m11 sweep.
- `scripts/lead_highrank_sweep.py` — r=9..16 sweep.
- `scripts/lead_general_block_search.py` — exact general block-frame Adam search.
- `scripts/make_m10_control.py` — shared-verifier m=10 control packaging.
- `notes_exact_constraints.md` — full derivation + R1–R3.
- `outputs/` — JSON/logs/npz+manifests/reports.
