# qd-p1-w21 — Rigorous numerical counterexample search for the Gap strip inequality with general PSD effects, d = 4..8

| Field | Value |
| :--- | :--- |
| Agent | `qd-p1-w21` (Pod 1 Gap Lemma sub-track, seat 21) |
| Lead / tree / task | `qd-pod1` / `tree-a7e8c2de89848c9d` / `task-35` |
| Round | Round 1, isolated (no other new pods' Round-1 outputs read) |
| Write scope | only `runs/round1/pod1_quantum_upper/agents/qd-p1-w21/` |
| Status | **negative numerical result; no strip-local counterexample found; no exact `Tr V_P > 3` candidate; Gap strip inequality remains open** |

## 0. Bottom line

**No feasible strip-local general-PSD configuration with `T = (1/d) Σ Tr X_i^b > 3`
was found for d = 4..8 (m = 11 real effects).** Every numerical point with
`T > 3` produced by the searches violates the sum constraint
`Σ_b X_i^b ⪯ I_d` and/or the orthogonality constraints
`X_i^b X_j^{b'} = 0` (`i ≠ j`, cyclic `|b−b'| ≤ 1`) at the 10⁻²–10⁻¹ level,
or at best leaves an orthogonality penalty `P = Σ Tr(X_p X_q)` of order 0.41
when the sum constraint is enforced exactly (projected search, d = 4).

- The value **T = 3 is attained exactly** by a rational (integer-matrix)
  classical configuration checked in exact `Fraction` arithmetic (d = 4,
  m = 11; three messages with `I_4` on columns 0, 2, 4), and numerically to
  residuals `≲ 7e-12` (d ≤ 7) / `6.5e-10` (d = 8) by cyclic projections found
  for every d = 4..8 with rank patterns summing to `3d`.
- **Prior Round-2 claims were reproduced exactly** (`T = 3.2219, 3.2463,
  3.4477` for classical-start d = 2, 3, 4 with violations 0.035–0.151;
  random starts `T = 8.20–10.98` with orthogonality violations 0.073–0.206;
  weak-penalty runs `T ≈ 12.03–12.06` with sum violation ≈ 0.097). All of
  these are **infeasible points**, not counterexamples.
- First-order (tangent-cone) SDP tests at the exact T = 3 boundary points
  (classical d = 2, 3, 4; and the new equality projection points d = 4..8)
  give maximal first-order trace increments `≤ 1.4e-8` (numerically zero,
  CLARABEL optimal / optimal_inaccurate), i.e. **no first-order ascent
  direction** leaving these boundary points was found.
- No candidate with `T > 3` exists in these outputs, so there is no
  rational/interval certificate of a counterexample; the exact-rational
  machinery below certifies the T = 3 constructions and quantifies residuals
  of the floating equality points.
- **The general Gap strip inequality `Tr V_{P_a} ≤ 3` (equivalently
  `T ≤ 3` in the strip-local uniform-H formulation) remains open.** Nothing
  here claims a proof, and nothing here claims `alpha*(C7⊠²) ≤ 10`.

## 1. Problem formulation (inherited from prior rounds)

For a fixed row-pair strip `P_a` in the `m = 11`, `C7 ⊠ C7` setting with
uniform `H = I_d/d`, set `X_i^b = d (A_i^{(a,b)} + A_i^{(a+1,b)})` for
message `i = 0..10` and column `b ∈ Z7`. Then:

```
X_i^b ⪰ 0,
Σ_{b=0}^{6} X_i^b ⪯ I_d                         (for every message i),
X_i^b X_j^{b'} = 0    for i ≠ j and |b − b'|_cyc ≤ 1,
maximise T = (1/d) Σ_{i,b} Tr X_i^b = Tr V_{P_a}.
```

A feasible point with `T > 3` is a strip-local falsifier of the Gap strip
inequality. Since `X ⪰ 0` for both factors,
`X_i^b X_j^{b'} = 0 ⇔ Tr(X_i^b X_j^{b'}) = 0`; the numerical optimisers use
the smooth nonnegative penalty `P(X) = Σ_conf Tr(X_p X_q)` (over unordered
confusable pairs `p < q`) or its scale-invariant version `P/tr(X)²`.

## 2. Methods and scripts

All scripts were run CPU-only with `CUDA_VISIBLE_DEVICES=""`,
`PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`,
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` and write only under
this agent directory.

| Script | Purpose |
| :--- | :--- |
| `scripts/prior_repro.py` | Self-contained re-run of prior Round-2 `strip_search_r2.py` / `strip_penalty_r2.py` loss and gradient (d=2,3,4, m=11) → `outputs/prior_repro_refined.json`, `outputs/prior_repro_weak.json`. |
| `scripts/psd_lib.py` | Shared loss/gradient/diagnostics library for general real PSD factors `X = V Vᵀ` (and complex-capable factors). |
| `scripts/ratio_search.py` | Scale-invariant ratio objective `f(X) = tr(X)/(d · max_i λ_max(A_i))`, with orthogonality penalty `g = P/tr²`; L-BFGS-B multi-start at d=4 (pilot: `outputs/ratio_test.json`). |
| `scripts/projected_search.py` | Feasibility search over the convex body `C = {X ⪰ 0, Σ_b X_i^b ⪯ I}` (per-message Dykstra projection); minimises `F = P + μ·max(0, d·target − tr)²`; pilot d=4 `outputs/projected_test.json`. |
| `scripts/tangent_check.py` | SDP (cvxpy/CLARABEL) for the maximal first-order trace increase `Σ Tr Y` subject to the linearised PSD, sum-constraint and orthogonality tangent constraints at a given T = 3 point → `outputs/tangent_check.json`. |
| `scripts/equality_points.py` | Stiefel-manifold Adam construction of cyclic orthogonal projections `P_0..P_6` with prescribed ranks summing to `3d`, d=4..8 → `outputs/equality_points.json`, `outputs/equality_projections.npz`. |
| `scripts/tangent_equality.py` | Tangent-cone SDP at the equality projection points d=4..8 → `outputs/tangent_equality.json` (d=4,5,6) and `outputs/tangent_equality_d78.json` (d=7,8). |
| `scripts/verify_exact_evidence.py` | Exact `Fraction` verification of the rational T=3 classical construction and exact rational residual bounds for the stored binary-float equality projections → `outputs/exact_evidence.json`. |

## 3. Results

### 3.1 Re-verification of prior Round-2 claims (reproduced exactly)

`prior_repro.py` reproduced the prior numbers to the printed digits. All are
infeasible (sum-constraint violation `max(0, λ_max(Σ_b X_i^b) − 1)` and
max-entry orthogonality violation `max_{conf pairs} max|X_p X_q|`):

| d | start | T | sum≤I violation | orthogonality max |
|---:|:---|---:|---:|---:|
| 2 | classical (λ=200, 600 it) | 3.221866 | 0.034799 | 0.016043 |
| 3 | classical | 3.246298 | 0.065759 | 0.020096 |
| 4 | classical | 3.447684 | 0.150795 | 0.026615 |
| 2 | random (λ=200) | 10.947091 | 0.003296 | 0.072691 |
| 3 | random | 10.984241 | 0.001901 | 0.205711 |
| 4 | random | 8.197280 | 0.000443 | 0.119756 |
| 2 | weak penalty (λ=4) | 12.048–12.058 | 0.0964–0.0972 | 0.0245–0.0402 |
| 3 | weak penalty (λ=4) | 12.051–12.053 | 0.0969–0.0971 | 0.0245–0.0432 |
| 4 | weak penalty (λ=4) | 12.033–12.051 | 0.0966–0.0976 | 0.0246–0.1375 |

The high-T classical-start values previously reported (`3.22–3.45`) are
therefore **confirmed**, and confirmed to be **strongly infeasible** points
(orthogonality residual 10²–10³ times the optimiser's `1e-4` stopping scale).

### 3.2 Scale-invariant ratio search (d=4 pilot)

The sum constraint is handled exactly by rescaling:
`f(X) = tr(X)/(d·max_i λ_max(A_i))` is the T achieved after optimal rescaling,
so a feasible T>3 point exists iff some X with orthogonality penalty `g→0`
has `f>3`. L-BFGS-B with penalty schedule `λ ∈ {1,10,100,1000,10⁴}` from 8
starts at d=4 gave only `f = 1.17–2.60` at `g ≈ 3.5e-7–5.5e-6`
(`outputs/ratio_test.json`). The exact classical configuration already gives
`f = 3, g = 0`; the optimiser did not find any `f > 3` branch. (This
pilot was run at d=4 only; no claim for d=5..8 from this method.)

### 3.3 Projected-gradient feasibility search (d=4 pilot)

With the sum constraint enforced **exactly** at every iterate (Dykstra
projection onto `{X ⪰ 0, Σ_b X_i^b ⪯ I}`) and a target `T ≥ 3.02`, minimising
`P(X) = Σ_conf Tr(X_p X_q)`:

| start | T | P | F | λ_max(Σ_b X_i^b) (sum violation) | orthogonality max eig |
|:---|---:|---:|---:|---:|---:|
| classical + noise | 3.019533 | 0.40985 | 0.41054 | 1.000000 (0) | 0.03246 |
| random rank 2 | 3.019453 | 6.1337 | 6.1346 | 1.000000 (0) | 0.09608 |
| random rank 1 | 3.019408 | 5.7693 | 5.7705 | 1.000000 (0) | 0.1261 |

So with the sum constraint exact, reaching T slightly above 3 leaves a
macroscopic nonzero orthogonality penalty (`P ≥ 0.41`, max product
`≥ 3.2e-2`), far from `P = 0`; these are **infeasible**, not counterexamples.
(The pilot used 120 Adam/backtracking projected-gradient iterations and 20
Dykstra sub-iterations; `outputs/projected_test.json`.)

### 3.4 Equality points T = 3 for d = 4..8

Cyclic orthogonal projections `P_0..P_6` (one message per column, 7 of the
11 messages active) with prescribed cyclic rank patterns were constructed to
machine precision (`loss = Σ_b ||P_b P_{b+1}||_F²`):

| d | rank pattern | Σ ranks | loss (float) | exact adjacent-orthogonality residual `max_b ||P_b P_{b+1}||_F` | exact projectivity residual `max_b ||P_b²−P_b||_F` |
|---:|:---|---:|---:|---:|---:|
| 4 | `(1,2,2,2,1,2,2)` | 12 = 3d | 8.77e-26 | 2.178e-13 | 7.69e-16 |
| 5 | `(2,2,3,2,2,3,1)` | 15 = 3d | 9.66e-26 | 2.081e-13 | 5.40e-16 |
| 6 | `(3,2,3,2,3,3,2)` | 18 = 3d | 9.12e-26 | 1.426e-13 | 8.59e-16 |
| 7 | `(3,3,4,3,3,4,1)` | 21 = 3d | 1.82e-22 | 7.143e-12 | 1.30e-15 |
| 8 | `(4,4,4,4,4,4,0)` | 24 = 3d | 1.34e-18 | 6.528e-10 | 8.12e-16 |

Exact residuals are computed in exact rational arithmetic from the stored
binary floats (`Fraction.from_float`); symmetry defect is exactly 0. The
stored points are **floating approximations**, not certified exact
feasible matrices (the residuals are tiny but nonzero). They establish
T = 3 attainment numerically for every d = 4..8 and extend the d=4..6
projection equality patterns of prior rounds to d=7,8.

### 3.5 Tangent-cone (first-order) ascent SDP at T = 3 boundary points

At a feasible T = 3 point `X0`, linearise all constraints and solve the SDP
for the largest first-order trace increase `Σ_p Tr Y_p`. Positive optimum
would indicate a branch to T > 3; here all optima are numerically zero:

| base T = 3 point | CLARABEL status | max first-order trace increase |
|:---|:---|---:|
| classical d=2 (3 messages, I on cols 0,2,4) | optimal | 2.29e-10 |
| classical d=3 | optimal | 5.34e-10 |
| classical d=4 | optimal | 7.22e-10 |
| d=4 equality projection `[1,2,2,2,1,2,2]` | optimal_inaccurate | 1.36e-07 |
| d=5 equality projection `[2,2,3,2,2,3,1]` | optimal | 1.28e-10 |
| d=6 equality projection `[3,2,3,2,3,3,2]` | optimal | 1.96e-09 |
| d=7 equality projection `[3,3,4,3,3,4,1]` | optimal | 5.56e-11 |
| d=8 equality projection `[4,4,4,4,4,4,0]` | optimal_inaccurate | 1.40e-08 |

These are numerical SDP solutions (not exact proofs); they show that none of
the known exact T = 3 boundary configurations is a first-order launch point
for a T > 3 deformation.

### 3.6 Exact rational / interval evidence

`verify_exact_evidence.py` (`outputs/exact_evidence.json`):

- **Exact rational feasible T = 3 point** (d = 4, m = 11): `X_0^0 = X_1^2 =
  X_2^4 = I_4`, all other `X_i^b = 0`. Checked in `Fraction` arithmetic:
  each message sum is `0` or `I_4 ⪯ I_4` exactly, all confusable products
  `X_i^b X_j^{b'} = 0` exactly (the three active columns 0, 2, 4 are pairwise
  cyclic distance ≥ 2), `Σ Tr X = 12`, `T = 12/4 = 3`, PSD is trivial
  (`0`/`I`). This is the exact extremal rational realization of the bound.
- **Exact rational residuals of stored equality projections** (table 3.4):
  these certify how far the stored binary floats are from feasibility in
  exact arithmetic: adjacent orthogonality residuals `2.2e-13 … 6.5e-10`,
  projectivity residuals `≤ 1.3e-15`, symmetry defect exactly 0.
- **No T > 3 certificate exists** because no feasible T > 3 candidate was
  found. Had one been found, `verify_exact_evidence.py`/a dedicated rational
  PSD LDLᵀ script would be the required next step (exact rational PSD effect
  matrices satisfying every constraint to an exact bound), before any claim.

## 4. Best violations and why they are infeasible

| candidate source | T | sum≤I violation | orthogonality violation | verdict |
|:---|---:|---:|---:|:---|
| prior classical-start d=4 (reproduced) | 3.447684 | 0.150795 | 0.026615 | infeasible: both constraints violated at ≥ 2.7e-2 |
| prior classical-start d=2,3 | 3.2219, 3.2463 | 0.0348, 0.0658 | 0.0160, 0.0201 | infeasible |
| prior random starts d=2,3,4 | 10.95, 10.98, 8.20 | 0.00044–0.00330 | 0.0727–0.2057 | infeasible: orthogonality violated ≥ 7e-2 |
| prior weak-penalty | 12.03–12.06 | ≈0.097 | 0.0245–0.1375 | infeasible |
| projected search d=4 (sum exact) | 3.019533 | 0 (exact) | P=0.4098, max eig 0.0325 | infeasible: orthogonality penalty macroscopic |
| ratio search d=4 | 1.17–2.60 (best f) | exact by rescaling | g≈1e-5–1e-7 | below 3; no T>3 branch found |

Every `T > 3` point violates at least one defining constraint by many orders
of magnitude above floating-point rounding (`≥ 1e-2`), so none is a
strip-local counterexample; the exact T = 3 point above is the best verified
feasible value.

## 5. Honest limitations and open status

- **No proof of the strip inequality** `Tr V_{P_a} ≤ 3` / `T ≤ 3` is given
  here; this seat's scope was numerical counterexample search and
  re-verification. The inequality remains **open**.
- d=4 pilots for the ratio and projected-gradient solvers were run; d=5..8
  were covered by equality-point construction and tangent-cone checks (and
  the prior d≤4 re-verification), not by full multi-start PSD optimization
  in this round. The negative result is therefore strongest for d=4 and for
  all known equality boundary points d=4..8.
- The first-order SDP zero values are numerical (CLARABEL) and do not rule
  out a non-local or second-order branch.
- The equality projection points are floating approximations (exact residuals
  in table 3.4 are nonzero); none is an exact rational certificate.
- No `alpha*(C7⊠²) ≤ 10` claim and no NPA/SDP certificate claim is made.

## 6. Reproduction

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w21
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/prior_repro.py
$PY -B -W error scripts/ratio_search.py --d 4 --seeds 1 --maxiter 60 --out ratio_test.json
$PY -B -W error scripts/projected_search.py --d 4 --starts 1 --iters 120 --mu 200 --out projected_test.json
$PY -B -W error scripts/tangent_check.py
$PY -B -W error scripts/equality_points.py
$PY -B -W error scripts/tangent_equality.py
$PY -B -W error scripts/verify_exact_evidence.py
```

Captured outputs are in `outputs/` (all JSON/NPZ, no binaries, no
`__pycache__`/`.pyc`).
