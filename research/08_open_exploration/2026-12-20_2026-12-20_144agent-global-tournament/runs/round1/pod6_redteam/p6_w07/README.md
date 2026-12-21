# p6_w07 — Unified Strong-Product Verification Harness

**Pod:** `pod6_redteam`  
**Status:** `computer-assisted (exact arithmetic)`  
**Candidate:** `false` (red-team verification infrastructure, not a new $\Theta(C_7)$ bound candidate)

## Files
- [products_harness.py](products_harness.py) — standalone exact-integer (`int8`/`int64`, stdlib + `numpy` only) strong-product constructor and independent-set verifier.
- [output.json](output.json) — captured verification output (`status: PASS`, `runtime_ms: 11.892`).
- [submission.json](submission.json) — tournament metadata matching `templates/SUBMISSION_TEMPLATE.json`.

## Verified Results (Exact Integer Arithmetic)

### Strong-Product Graphs
Every adjacency matrix was verified to be binary `{0,1}`, zero-diagonal, symmetric, degree-regular with exact edge count, and identical to the direct coordinate-wise closed-neighborhood product rule:

| Graph | Vertices | Degree | Edges | Extra check |
|---|---:|---:|---:|---|
| $C_5^{\boxtimes 2}$ | 25 | 8 | 100 | matches factor rule |
| $C_7^{\boxtimes 2}$ | 49 | 8 | 196 | matches factor rule |
| $C_7 \boxtimes \overline{C_7}$ | 49 | 14 | 343 | matches factor rule |
| $C_7^{\boxtimes 3}$ | 343 | 26 | 4459 | matches factor rule & associativity `(C7⊠C7)⊠C7 == C7⊠(C7⊠C7)` |
| $C_5^{\boxtimes 4}$ | 625 | 80 | 25000 | matches factor rule |

### Independent-Set Witnesses (Dual-Checked: Matrix + Direct Factor Rule)
| Witness | Size | Pairs Checked | Conflicts | Maximal (uncovered) | Negative Control |
|---|---:|---:|---:|---:|---|
| `C5_sq_5` | 5 | 10 | 0 | true (0) | rejected (2 conflicts) |
| `c5_nonlinear_keyed_flat_4d_25` | 25 | 300 | 0 | true (0) | rejected (2 conflicts) |
| `C7_sq_10` (Baumert et al., 1971) | 10 | 45 | 0 | true (0) | rejected (2 conflicts) |
| `C7_x_Cbar7_diag_7` (`{(i,i)}`) | 7 | 21 | 0 | true (0) | rejected (1 conflict) |
| `C7_cube_33` (Baumert et al., 1971) | 33 | 528 | 0 | true (0) | rejected (3 conflicts) |

Additional exact $\mathbb{F}_5$ check on `c5_nonlinear_keyed_flat_4d_25`:
- Not an $\mathbb{F}_5$-affine subspace (`400` addition-closure failures containing `(0,0,0,0)`).
- Exact $\mathbb{F}_5$-affine rank: `3` (lies in `x_2 = 2 x_1`, while `x_3 - 3 x_4 = x_1^2 mod 5` takes quadratic residues `{0, 1, 4}`).
- Not a $2 \times 2$ block Cartesian product (`block1_size = 5`, `block2_size = 15`).

## Cross-Checks & Scope Boundaries
- **Verified independently (separate shell check):** exact vertex-list equality with `scripts/calibration_suite.py:c5_nonlinear_keyed_flat_4d()` and `external/c7_proof_bundle/certificates/witness_k2_10.json` / `witness_k3_33.json`, plus adjacency equality with `calibration_suite.strong_product` / `strong_power`.
- **Proved vs. not proved:** This script verifies exact zero-conflict *lower-bound* witnesses and graph structures (not optimality upper bounds such as $\alpha(C_7^{\boxtimes 3}) \le 33$ or any new $\Theta(C_7)$ bound). Values in `reference_rates_float` (`sqrt(5)`, `10^(1/2)`, `33^(1/3)`, `vartheta(C7)`, `vartheta(Cbar7)`) are informational floating-point numbers only.
- **Closed-bucket check:** Closest buckets are `[1, 3, 27]` only as background context; this harness proposes no relaxation or upper-bound engine. Nothing was killed or refuted; no candidate gate was submitted (`is_candidate: false`).

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w07/products_harness.py \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w07/output.json
```
