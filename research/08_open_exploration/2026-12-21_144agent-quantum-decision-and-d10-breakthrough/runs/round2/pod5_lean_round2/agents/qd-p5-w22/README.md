# qd-p5-w22 — Round 2 rational-Farkas / Schur-PSD bridge

**Status:** ready and kernel-verified. General multi-block Farkas theorem proved
from exact rational rank-one factorizations, plus a concrete deterministic
2-block / 3-equation / 2-free-variable fixture. No production Pod-1/Pod-4
rational SDP system was available yet, so this is a certified bridge and fixture,
not an exclusion certificate for the live NPA model.

## Deliverables

- `qd-p5-w22.lean` — standalone Lean 4.32.2 (`Init` + `Init.Omega` only),
  includes the Round-1 rational matrix/Schur/LDL library plus Round-2 bridge.
- `compile.log`, `axioms.log`, `exit_code.txt` — compile exit `0`; 30 selected
  kernel `#print axioms` lines, no errors/warnings. Axiom union
  `{Classical.choice, Quot.sound, propext}`.
- `lean_manifest.json` — strict v1.1.0 manifest, 30 audited declarations.
- `verifier_result.json` / `verifier_stdout.txt` / `verifier_stderr.txt` —
  strict verifier `ok: true`, 140/140 checks pass, pinned Lean replay clean.
- `rational_farkas_bridge.py` — exact-`Fraction` helper: extracts
  `S_b = sum_k y_k C_{b,k}`, checks rank-one factors, writes verifier-format
  manifests.
- `fixture_system.json`, `fixture_manifest.json`, `extracted_S.json`,
  `fixture_good_result.json`, `fixture_good_stdout.txt` — accepted deterministic
  rational fixture (`ok: true`, `accepted_as_certificate: 1`).
- `tampered_manifest.json`, `fixture_tampered_result.json`,
  `fixture_tampered_stdout.txt` — rejected fixture (rhs changed to `[0,0,0]`,
  dual objective `0` instead of strictly negative); verifier reports
  `ok: false`, `failed: 1`, exit `1`.
- `submission.json` — machine-readable summary.

## Lean bridge

The general theorem is `Pod5.rational_farkas_infeasible`. For any finite family
of PSD blocks `X_b`, free variables `z_v`, rational coefficient matrices
`C_{b,k}`, free-variable coefficients `F_{v,k}` and rational `rhs_k`, suppose a
feasible `(X,z)` exists for

`sum_b <C_{b,k}, X_b> + sum_v F_{v,k} z_v = rhs_k` for all `k`.

Given a rational multiplier vector `y`, nonnegative rational weights `w_{b,r}`
and rational vectors `v_{b,r}` such that for every block

`S_b := sum_k y_k C_{b,k} = sum_r w_{b,r} v_{b,r} v_{b,r}^T` (exact `rankSum`),

with `sum_k y_k F_{v,k} = 0` for every free variable and
`sum_k y_k rhs_k < 0`, Lean derives `False`.

Core lemmas:
`Pod5.inner_blockDual` (linearity of Frobenius pairing),
`Pod5.rankSum_nonneg` (inner product of a nonnegative rank-one factorization
with a PSD matrix is nonnegative),
`Pod5.dual_eq_block_free` (weighted system equations split into block and free
parts), `Pod5.rational_farkas_infeasible`, and the concrete
`Pod5.fx_infeasible`.

## Concrete exact rational fixture

`y = (1,1,1)`, `rhs = (0,0,-1)`, free coefficients
`F_0=(1,-1,0)`, `F_1=(0,1,-1)`; blocks both size 2:

- `block0`: `C=( [[1,0],[0,0]], [[0,0],[0,1]], [[1,0],[0,0]] )`,
  `S_0 = [[2,0],[0,1]] = 2*(1,0)(1,0)^T + 1*(0,1)(0,1)^T`.
- `block1`: `C=( [[1,1],[1,1]], [[1,0],[0,0]], [[0,0],[0,0]] )`,
  `S_1 = [[2,1],[1,1]] = 1*(1,1)(1,1)^T + 1*(1,0)(1,0)^T`.
- Free dual residuals are both `0`; dual objective `y·rhs = -1 < 0`.

`rational_farkas_bridge.py --selftest` recomputes `S_b` exactly. Official
`checks/verify_rational_farkas.py` accepts `fixture_manifest.json` and rejects
`tampered_manifest.json`.

## Honest limits / blockers

No production exact-rational Pod-1/Pod-4 system certificate existed at delivery
time (Pod-4 reports `VQ_exact_rational_*` still absent; floats only). Once a
`rational_farkas` system JSON exists, this bridge's `extract_S`/manifest helper
and Lean theorem apply directly. No claim on `alpha*(C7⊠²)` is made here.
