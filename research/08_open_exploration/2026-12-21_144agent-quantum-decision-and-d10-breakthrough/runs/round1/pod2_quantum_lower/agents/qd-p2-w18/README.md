# qd-p2-w18 — Homotopy / continuation / penalty annealing for m=11 ensembles

**Agent:** `qd-p2-w18` (Pod 2, Round 1)
**Tree / task:** `tree-a7e8c2de89848c9d` / `task-36`, pod lead `qd-pod2`
**Assignment:** Homotopy/continuation/penalty annealing for m=11 ensembles on
`C7 ⊠²` (local dimensions d=3..7 main runs, exact-sum block-frame/Stiefel).
**Status:** `numerical` — **no m=11 feasible ensemble; no residual `<1e-12`;
no `povm_code` manifest or exact certificate claimed.**
**Best residual metric across all saved candidate arrays:**
`6.66345625900234e-4` (`addmsg_sq_d7_s0_end`, d=7, K=7, m=11; sum residual
`3.61e-16`, min eig beta `-8.33e-17`, min eig rho `+1.4285e-1`).
`alpha*(C7⊠²) in {10,11}` is unchanged.

---

## 1. Method

Exact-sum block-frame (Stiefel) parametrisation of a general PSD beta
ensemble at ambient/local dimension d (= rank of rho; K=d factor rank is
complete for general PSD beta at Schmidt rank d):

```
Q_i is (NV*K) x d, blocks Q_i^u (K x d),   Q_i^* Q_i = I_d
A_i^u = (Q_i^u)^* Q_i^u >= 0,             sum_u A_i^u = I_d
rho = diag(lam),  lam = softmax(theta) on the simplex
beta_i^u = rho^{1/2} A_i^u rho^{1/2}
sum_u beta_i^u = rho exactly (machine precision),  beta_i^u >= 0
```

For a symmetric non-negative edge-weight matrix `Mw(w) = I + w*(M - I)`
(diagonal always weight 1, w: 0 -> 1) two non-negative penalties were used:

- **trace/Fo penalty:** `F_w = 2 sum_{i<j} sum_{u,v} Mw[u,v] Tr(beta_i^u beta_j^v)`
  (linear in Tr products; `F_w=0` iff all weighted cross products vanish);
- **squared-Frobenius cross penalty:**
  `G_w = 2 sum_{i<j} sum_{u,v} Mw[u,v] ||beta_i^u beta_j^v||_F^2`
  (directly targets the verifier's cross-product residual; `G_w=0` iff
  weighted cross products vanish).

Gradients w.r.t. Q and theta were derived analytically (Wirtinger/Stiefel
tangent projection + polar retraction, Adam on the product of Stiefel
manifolds x simplex) and validated against finite differences in
`scripts/calibrate.py` / `outputs/calibration.json`:
max directional relative error `4.5e-9` (Fo, d3 K3), `8.6e-8` (Fo, d3 K1),
`7.4e-9` (Fo, d4), `1.6e-9` (sq, d3), `1.1e-8` (sq, d4); theta gradients
`1e-10..4e-8`; Stiefel violation `~1e-15`.

### Exact feasible starts for the empty graph (w=0, diagonal-only mask)

- `init_diagonal`: per-rho-eigen-direction vertex partition (or independent
  partitions per direction), `Q_i^u = sqrt(a_i^u) e_c e_c^*`. Exact
  `F_diag = 0` (up to `0.0`), sum residual `~1e-16`.
- `init_rotated` (non-diagonal in the rho eigenbasis): each message gets a
  private vertex group and a random unitary `U_i`; its d basis projectors
  are grouped onto `min(d,|G_i|)` vertices: `A_i^u = U_i diag(indicator) U_i^*`.
  Exact diagonal-only feasibility (`F_diag=0`, sum residual `~1e-16`,
  Stiefel violation `~1e-15`), with non-zero off-diagonal coherences
  (`max|offdiag A| ~0.42..0.49`).
- **Structural observation:** at an ensemble diagonal in the rho
  eigenbasis the block-frame gradient `G_A = 2 D (Mw@A_j) D` is diagonal and
  the polar-retracted flow stays in the diagonal subspace (observed: A
  remained exactly diagonal, off-diagonal max 0.0). Moreover, for a full-mask
  solution diagonal in the rho eigenbasis, each eigen-direction reduces to a
  scalar assignment whose active vertices for different messages must be
  pairwise non-confusable, forcing `m <= alpha(C7⊠²)=10`. Thus genuine
  m=11 structure must be non-diagonal in the rho eigenbasis, which motivated
  the rotated start.
- Exact **m=10 classical control** (independent set
  `{0,2,12,15,17,26,29,31,41,46}`): `verify_ensemble` residual 0.0, feasible.
  Only used locally as a continuation seed; no manifest/claim on it.

---

## 2. Results

All residuals below are the shared `common/c7sq.py::verify_ensemble` metric
`max(sum_residual, cross_product_fro_max)`. Sum residual is machine
precision `~1e-16` throughout because the parametrisation enforces it
exactly; the positive floor is in the cross-product residual. Every saved
array was independently re-audited in `scripts/summarize.py`
(`outputs/summary.json`); `n_arrays=22`, `n_feasible_numeric_1e-12=0`.

### 2.1 Edge-weight homotopy — trace/Fo penalty (rotated non-diagonal start, seed 7)

| tag | d | init cross (w=0) | best residual (stage, w) | final cross | final Fo_trace | final sum |
|---|---:|---:|---|---:|---:|---:|
| `pilot_rot_d3_s7` | 3 | 1.049e-1 | 9.985e-2 (1, .01) | 1.102e-1 | 1.5002 | ~5.6e-16 |
| `rot_d4_s7` | 4 | 5.890e-2 | 4.135e-2 (1, .01) | 1.832e-1 | 0.8564 | ~9.4e-16 |
| `rot_d5_s7` | 5 | 3.698e-2 | 3.660e-2 (1, .01) | 6.580e-2 | 0.5765 | ~5.6e-16 |
| `rot_d6_s7` | 6 | 2.930e-2 | 2.807e-2 (1, .01) | 6.842e-2 | 0.5514 | ~3.3e-16 |
| `rot_d7_s7` | 7 | 1.987e-2 | 1.841e-2 (1, .01) | 5.322e-2 | 0.4614 | ~3.9e-16 |
| `pilot_d3_ind_s1` (diagonal start) | 3 | 9.821e-3 | 1.366e-1 (1, .0156) | 1.406e-1 | 1.5000 | ~2.2e-16 |

Trajectory: Fo_trace drops monotonically along w (e.g. d=7: 2.4638 at w=0 ->
0.6196 at w=.01 -> 0.4614 at w=1) and stalls at a positive floor; the full
cross residual is smallest at the first small-w stage and rises as the
trace penalty trades cross overlap against trace. Positive floors:
d3 1.500, d4 0.856, d5 0.577, d6 0.551, d7 0.461. **Never approaches 0.**

### 2.2 Edge-weight homotopy — squared-Frobenius cross penalty (rotated start, seed 7)

| tag | d | init cross | best residual (stage, w) | final cross | final Fo_trace | final G_sq_full |
|---|---:|---:|---|---:|---:|---:|
| `sq_d3_s7` | 3 | 1.049e-1 | 3.541e-2 (10, 1.0) | 3.541e-2 | 2.8004 | 3.451e-2 |
| `sq_d5_s7` | 5 | 3.698e-2 | 9.638e-3 (1, .01) | 1.090e-2 | 1.5011 | 4.022e-3 |
| `sq_d7_s7` | 7 | 1.987e-2 | 5.140e-3 (1, .01) | 8.318e-3 | 0.9777 | 1.402e-3 |

`G_sq_full` decreases along the homotopy (d=7: 2.572e-3 at stage 1 ->
1.402e-3 at w=1), but the max cross residual is again smallest at the
first small-w stage and rises afterwards (one heavy/tail mode vs. sum of
squares trade). Positive floors: best residual `5.14e-3` at d=7.

### 2.3 Continuation from an exact feasible m=10 code + random 11th message

Full-mask squared-cross optimisation of all 11 messages, initialized as
the exact classical m=10 block-frame code plus a Haar-random 11th
Stiefel frame (200 steps, Adam lr .02 -> .003, seed 0):

| tag | d | m=10 code residual | init m=11 cross | init Fo | final residual | final Fo | final G_sq_full |
|---|---:|---:|---:|---:|---:|---:|---:|
| `addmsg_sq_d5_s0_end` | 5 | 0.0 | 2.2947e-3 | 0.7368 | **1.3066e-3** | 0.6504 | 5.218e-4 |
| `addmsg_sq_d7_s0_end` | 7 | 0.0 | 1.1692e-3 | 0.5179 | **6.6635e-4** | 0.4651 | 1.901e-4 |

This was the strongest bounded trajectory: residual decreases monotonically
until plateauing at `6.66e-4` (d=7), still ~6.7e8 x above the `1e-12`
threshold. It is a numerical near-candidate only.

### 2.4 Full-mask polish from the squared-annealing best candidates

| tag | source | start residual | after 200 steps residual | start G_sq | end G_sq |
|---|---|---:|---:|---:|---:|
| `polish_sq_d5_s7_best` | `sq_d5_s7_best` | 9.638e-3 | 1.046e-2 | 7.457e-3 | 4.045e-3 |
| `polish_sq_d7_s7_best` | `sq_d7_s7_best` | 5.140e-3 | 6.846e-3 | 2.572e-3 | 1.473e-3 |

`G_sq_full` decreases while max cross residual slightly increases — another
confirmation that minimizing the sum-of-squares penalty is not monotone in
the `cross_product_fro_max` residual metric. No polish improved the best
residual.

---

## 3. Honest conclusion

- **The edge-weight homotopy never reaches exact feasibility at m=11.** It
  stalls at positive cross-product floors (`~5e-3..1e-1` depending on
  d/objective/init), with trace floors `Fo_trace ~0.46..1.50`.
- Best numeric residual found: **`6.663456e-4`** (`d=7, K=7`,
  `addmsg_sq_d7_s0_end`), from the m=10 + 11th-message continuation, not
  from the edge-weight anneal itself.
- All residuals are at least ~6.7e8 times above `1e-12`; there is **no
  survivor that could be a numerical witness**, so no exact
  cyclotomic/algebraic lift was attempted and **no `povm_code` manifest was
  created**. `alpha*(C7⊠²) in {10,11}` remains open.
- Saved arrays are exact-sum PSD near-ensembles (`min_eig_beta >= -8.4e-17`,
  `min_eig_rho > 0`) with `sum_residual <= 1e-15`; they are
  `checked_noncertificate` numerical candidates only.
- Bounded scope note: the remaining two exploration ideas (soft-sum
  penalty annealing, and d=9/11 add-message runs) were stopped at the
  Round-1 wrap-up directive; they are not reported/claimed.

---

## 4. Files and reproduction

Scripts (`scripts/`):

- `homotopy_lib.py` — block-frame objective/gradients (Fo and squared-Frob),
  Stiefel projection/polar, diagonal and rotated exact w=0 initializations,
  pack/audit/save helpers, Adam stage.
- `calibrate.py` — finite-difference gradient checks + exact t=0/m=10 sanity.
- `anneal_edges.py` — edge-weight homotopy driver (`--objective fo|sq`).
- `add_message.py` — m=10 classical code + random 11th message continuation.
- `polish.py` — full-mask polish of a saved candidate.
- `summarize.py` — independent re-audit of every saved `.npz` with
  `common/c7sq.verify_ensemble`; writes `outputs/summary.json`.

Outputs (`outputs/`):

- `summary.json` — aggregate of all 9 trajectories + 22 audited arrays;
  best array + honesty block.
- `calibration.json`, `logs/*.log` — calibration and run logs.
- `trajectories/*.json` — full per-stage residual/Fo/G_sq/lam trajectories
  (9 files: `pilot_d3_ind_s1`, `pilot_rot_d3_s7`, `rot_d4_s7`..`rot_d7_s7`,
  `sq_d3_s7`, `sq_d5_s7`, `sq_d7_s7`).
- `polish/*.json` — add-message and polish trajectories
  (`addmsg_sq_d5_s0`, `addmsg_sq_d7_s0`, `polish_sq_d5_s7`, `polish_sq_d7_s7`).
- `arrays/*.npz` + `*.manifest.json` — explicit `Q, theta, rho, betas` arrays
  with SHA-256 manifests. Best:
  `arrays/addmsg_sq_d7_s0_end.npz` (residual `6.66345625900234e-4`).

Reproduction (from this agent directory; no installs, no git):

```
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/calibrate.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/summarize.py
```

All writes are confined to `runs/round1/pod2_quantum_lower/agents/qd-p2-w18/`.
No subagents spawned. No protected/prior files modified.
