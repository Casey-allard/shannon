# SEARCH_REPORT_R2 — qd-p1-w21 (Round 2, Gap strip general PSD counterexample search)

| Field | Value |
| :--- | :--- |
| Agent | `qd-p1-w21` (Pod 1 Gap Lemma sub-track, Round 2) |
| Lead / tree / task | `qd-pod1` / `tree-a7e8c2de89848c9d` / `task-41` |
| Round | Round 2, `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w21/` only |
| Status | **negative numerical result: no feasible strip-local general-PSD configuration with `T = (1/d) Σ Tr X_i^b > 3` found for d=4..8; Gap strip inequality remains open** |

## 0. Bottom line

**No strip-local counterexample `Tr V_{P_a} > 3` was found in Round 2.**
Improved multi-start ratio maximisation, projected-gradient feasibility search
(with the sum constraint enforced exactly), symmetry/geometry seeds from the
Round-1 extremal `qd-p1-w19` (d=4, `Σ dim V_i = 13 > 12`) and `qd-p1-w20`
(d=7 cyclic projections with `λ_max(Σ_b P_b) = 22/7 > 3`) structures, and
multi-start perturbations all failed to produce a feasible point above 3.
Every point with `T > 3` has a macroscopic orthogonality penalty (`P ≥ 0.078`
at d=4 target 3.02 and larger at higher d); all feasible points found
satisfy `T ≤ 3`.

- The **exact rational T=3 witnesses** for d=4..8 are verified in exact
  integer/rational arithmetic: `X_0^0 = X_1^2 = X_2^4 = I_d`, all other
  `X_i^b = 0` (trace `3d`, all constraints exact).
- The w19 subspace-dimension counterexample and w20 operator-sum
  counterexample **do not lift** to trace violations: SDP-optimal PSD
  effects supported on the w19 ranges give `T = 2.329` (d=4) and the w20
  construction with complement effects gives `T = 19/7 = 2.714` (d=7).
- No candidate with `T > 3` exists in these outputs, so there is no
  rational/interval counterexample certificate to issue. All claims are
  honest negative/partial numerical results; the strip inequality itself
  remains unproved and unrefuted here.

## 1. Problem and Round-1 context used

Strip-local formulation (unchanged): `m=11`, `X_i^b ⪰ 0` on `C^d`,
`Σ_b X_i^b ⪯ I_d` per message i, `X_i^b X_j^{b'} = 0` for `i ≠ j`,
`|b−b'|_cyc ≤ 1`, maximize `T = (1/d) Σ_{i,b} Tr X_i^b = Tr V_{P_a}`.

Round-1 seeds (read-only, same pod):
- `qd-p1-w19`: explicit d=4 subspace arrangement `R_i^b` with
  `Σ_i dim V_i = 13 > 12 = 3d` (subspace-dimension lemma false).
- `qd-p1-w20`: d=7 cyclic rank-1 projections `P_b = U^b |w><w| U^{-b}/616`,
  `w=(4,15,-5,15,0,5,10)`, adjacent-orthogonal, `λ_max(Σ_b P_b) = 22/7 > 3`.
- Round-1 equality projections (d=4..8) and exact rational classical T=3.

## 2. Round-2 methods and scripts

All CPU-only (`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`,
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`,
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`), writes only under
this agent directory.

| Script | What it does |
| :--- | :--- |
| `scripts/seed_analysis.py` | Per-message SDP (CLARABEL) optimising `Σ_b Tr X_{i,b}` subject to `X_{i,b}` supported on given range bases and `Σ_b X_{i,b} ⪯ I_d`: exact subspace-restricted optimum for w19 / w20 / embeddings. |
| `scripts/build_seeds.py` | Builds 18 seed configurations (classical, equality projections, w19 d=4..8 with SDP-optimal effects, w20 base and complement variants) → `outputs/seeds_r2.npz`, `outputs/seeds_r2_meta.json`. |
| `scripts/r2_ratio.py` | Scale-invariant ratio maximisation `f = tr(X)/(d max_i λ_max(A_i))`, loss `−f + λ P/tr²`, L-BFGS-B continuation `λ = 10,100,1000,10⁴`, all seeds + random starts, d=4..8. |
| `scripts/r2_pg.py` | Vectorised Dykstra projection onto `C = {X ⪰ 0, Σ_b X_i^b ⪯ I}`; minimises `F = P + μ max(0, d·target − tr)²` with target 3.02, all seeds + random, d=4..8. |
| `scripts/r2_pg_curve.py` | Same projected search for targets `T = 3.001 … 3.2` at d=4,5 (classical/equality), d=7 (w20 C024), measuring the minimal penalty floor `P_min(T)`. |
| `scripts/r2_multistart.py` | 29 additional projected-gradient runs: perturbed d=4 equality/w19/classical seeds (noise 0.005/0.02/0.08) and random feasible starts at d=4,5,7. |
| `scripts/exact_T3_witnesses.py` | Exact integer/rational verification of T=3 witnesses d=4..8 and the w20 `22/7` eigen-identity. |
| `scripts/psd_lib.py` | Shared confusable-pair bookkeeping helpers. |
| `scripts/tangent_check.py` | Copy of the Round-1 tangent-cone SDP helper (no new Round-2 tangent run was completed before wrap-up). |

## 3. Results

### 3.1 SDP-optimal trace on w19 / w20 seeds (`outputs/seed_analysis.json`, `seeds_r2_meta.json`)

For a fixed range arrangement, solving the per-message SDP gives the exact
maximum trace of PSD effects supported in those ranges. Results:

| seed | d | # messages | max trace | T | max cross-span inner product |
| :--- |---:|---:|---:|---:|---:|
| w19 d=4 ranges | 4 | 7 | 9.316058 | **2.329015** | 1.1e-15 |
| w19 + direct-sum d=5 | 5 | 10 | 12.316058 | 2.463212 | 1.1e-15 |
| w19 + direct-sum d=6 | 6 | 11 | 13.316058 | 2.219343 | 1.1e-15 |
| w19 + direct-sum d=7 | 7 | 11 | 13.316058 | 1.902294 | 1.1e-15 |
| w19 + direct-sum d=8 | 8 | 11 | 13.316058 | 1.664507 | 1.1e-15 |
| w20 base d=7 (7 lines) | 7 | 7 | 7.000000 | 1.000000 | 2.4e-17 |
| w20 + complements C_0,C_2,C_4 | 7 | 10 | 19.000000 | **2.714286 (=19/7)** | ~1e-15 |
| w20 + complements C_1,C_3,C_5 | 7 | 10 | 19.000000 | 2.714286 | ~1e-15 |

The w20 complement spaces `C_b = span(P_{b-1},P_b,P_{b+1})^⊥` all have
dimension 4; with three complement messages at the independent columns
`{0,2,4}` the remaining columns have zero available subspace (orthogonal
complement intersection of the confusable original lines and extra
supports is 0 in every tested placement). Even the best w20-derived seed
reaches only `T = 19/7 < 3`. Thus neither Round-1 counterexample to the
stronger auxiliary statements yields a strip-local trace violation directly.

### 3.2 Multi-seed ratio maximisation d=4..8 (`outputs/r2_ratio.json`, 28 runs)

Loss `−f + λ g` with `f = tr/(d max_i λ_max(A_i))`, `g = P/tr²`, continuation
`λ = 10, 100, 1000, 10⁴`, `maxiter=140` per stage.

- Feasible seed starts (classical, equality projections, w19, w20) stayed at
  their seed values (max final `f = 3.000000` for classical/equality seeds;
  w19 lower; w20 19/7) with `g ≈ 0–3e-6`.
- Random starts reached high `f` (up to 7.9) **only while `g ≈ 0.03–0.05`**
  (orthogonality badly violated). Under strong penalty they ended at
  `f = 1.59–2.49` with `g ≈ 1e-7–4e-6`, all below 3.
- **No run produced `f > 3` with small `g`.** The largest final `f` overall
  is 3.000000 (the feasible seed value).

### 3.3 Projected-gradient feasibility search (`outputs/r2_pg.json`)

Sum constraint exact (Dykstra projection onto `C`), target `T ≥ 3.02`,
`μ = 200`, 200 iterations, all seeds + random per d. Final points:

| d | seed | final T | orthogonality penalty P | best T with T≥3.02 (P) |
|---:|:---|---:|---:|:---|
| 4 | eqproj / classical | 3.019338 | **0.07759** | 3.040402 (P=0.16379) |
| 4 | w19 | 3.019340 | 3.2224 | 3.020001 (P=3.2825) |
| 4 | random | 3.019234 | 6.117 | 3.020725 (P=6.191) |
| 5 | eqproj / classical | 3.019536 | **0.09800** | 3.020691 (P=0.10824) |
| 5 | w19 | 3.019581 | 3.6902 | 3.027946 (P=3.8071) |
| 6 | eqproj / classical | 3.019612 | **0.11807** | 3.020137 (P=0.12481) |
| 6 | w19 | 3.019725 | 4.9727 | 3.023663 (P=5.0719) |
| 7 | eqproj / classical | 3.019613 | **0.13776** | 3.021270 (P=0.15630) |
| 7 | w20 C024 | 3.019898 | 2.8662 | 3.021069 (P=2.9481) |
| 7 | w20 C135 | 3.019925 | 2.8651 | 3.021069 (P=2.9481) |
| 7 | w20 base | 3.019566 | 8.8992 | 3.020085 (P=8.9531) |
| 7 | w19 | 3.019693 | 6.5920 | 3.020292 (P=6.6610) |
| 8 | eqproj / classical | 3.019710 | **0.15821** | 3.020098 (P=0.17083) |
| 8 | w19 | 3.019455 | 8.4347 | 3.020078 (P=8.5048) |
| 8 | random | 3.019656 | 11.82 | 3.403908 (P=15.516) |

The lowest penalty floors at `T ≈ 3.02` come from the classical/equality
basin and grow roughly linearly with d: `P ≈ 0.0776, 0.0980, 0.1181, 0.1378,
0.1582` for d=4..8. Every `T ≥ 3.02` point has `P > 0` (≥ 0.078), i.e. is
infeasible; w20/w19 seeds and random starts are far worse. No feasible
`T > 3` point was found.

### 3.4 Penalty floor `P_min(T)` vs excess trace (`outputs/r2_pg_curve.json`)

Projected-gradient minimisation of `P` at fixed trace targets `T = 3 + ε`
(classical/equality seeds, d=4 and d=5, d=7 w20 C024):

| target T | d=4 P_min | d=5 P_min |
|---:|---:|---:|
| 3.001 | 2.32e-3 | 3.19e-3 |
| 3.002 | 6.32e-3 | 8.23e-3 |
| 3.005 | 1.84e-2 | 2.32e-2 |
| 3.010 | 3.85e-2 | 4.83e-2 |
| 3.020 | 7.87e-2 | 9.88e-2 |
| 3.050 | 2.11e-1 | 3.07e-1 |
| 3.100 | 8.81e-1 | 7.74e-1 |
| 3.200 | 1.81 | 2.27 |

For small `ε`, `P_min ≈ 3.9 ε` (d=4) and `P_min ≈ 4.9 ε` (d=5): the
orthogonality penalty vanishes linearly as `T → 3⁺` and is positive at every
`ε > 0` tested, consistent with a smooth boundary at `T=3` (a local
quadratic maximum with zero first-order ascent, cf. Round-1 tangent SDPs).
The w20 C024 seed has a much higher floor (`P_min ≈ 2.77–4.19` for
`T=3.001..3.2`), i.e. it lies in a different, worse basin.

### 3.5 Multi-start perturbations (`outputs/r2_multistart.json`, 29 runs)

- Perturbing the d=4 equality seed by symmetric noise `0.005, 0.02, 0.08`
  gave best `P(T≈3.02) = 0.0912` (noise 0.005), `0.410`, `2.51` — all worse
  than the unperturbed equality seed (`P = 0.0776`). Perturbed classical
  seeds behaved similarly; w19 perturbations stayed at `P ≥ 0.87–4.2`.
- 20 random feasible starts at d=4,5,7 (10/6/4) all converged to
  `P ≈ 5.65–10.2` at target `T ≈ 3.009–3.01`, far above the equality basin.
- No start produced a lower penalty floor or a feasible `T > 3`.

### 3.6 Exact rational T=3 witnesses and exact w20 check (`outputs/exact_T3_witnesses.json`)

- For every `d = 4,5,6,7,8`, the integer/rational configuration
  `X_0^0 = X_1^2 = X_2^4 = I_d` (all other `X_i^b = 0`, `m=11`) is checked
  in exact integer arithmetic: every message sum is `0` or `I_d` (so
  `⪯ I_d` exactly), all confusable products are exactly zero (the three
  active columns 0,2,4 are pairwise cyclic distance ≥ 2 so there is no
  confusable nonzero pair), `Σ Tr X = 3d`, `T = 3` exactly; PSD is trivial
  (`0`/`I_d`). These are exact rational T=3 witnesses for all d=4..8.
- w20 exact check: `w=(4,15,-5,15,0,5,10)`, `||w||²=616`, `Σw=44`, all seven
  adjacent inner products `w_b·w_{b+1}=0` exactly, and the all-ones
  direction is an exact eigenvector of `Σ_b P_b` with eigenvalue
  `44²/616 = 22/7 > 3` (exact rational eigen-equation verified).
- **No T > 3 candidate exists**, hence no rational/interval certificate of
  a counterexample is claimed. All positive-T>3 numerical points listed
  above are infeasible (orthogonality penalty `P ≥ 0.078`, and larger in
  every other basin), not counterexamples.

## 4. Honest limitations

- Negative numerical result only; no global upper bound or proof.
- Ratio and projected searches use local nonconvex optimisation; multi-start
  and symmetry/geometry seeds (w19/w20/w20 complements/equality/classical/
  random) were tried, but no exhaustive global certificate (e.g. complete
  SDP hierarchy) was completed in this round.
- The w20 extra-message seed values `19/7` were computed in the seed build
  (captured in `seeds_r2_meta.json`); `seed_analysis.json` captured the
  base and w19 rows before its longer w20-placement loop was wrapped up.
- The exact residuals of the floating equality projections from Round 1
  remain as recorded there; the new exact T=3 witnesses are the integer
  0/I matrices above.
- Tangent-cone SDP helper was copied for reference; no new Round-2 tangent
  SDP run was completed before wrap-up (Round-1 tangent values
  `≤1.4e-8` for d=2..8 boundary points remain read-only context).
- No claim on `alpha*(C7⊠²) ∈ {10,11}`; the Gap strip inequality remains
  open.

## 5. Files

See `README.md` for the full map. Captured outputs:
`outputs/seed_analysis.json`, `outputs/seeds_r2.npz`,
`outputs/seeds_r2_meta.json`, `outputs/r2_ratio.json`, `outputs/r2_pg.json`,
`outputs/r2_pg_test.json`, `outputs/r2_pg_curve.json`,
`outputs/r2_multistart.json`, `outputs/exact_T3_witnesses.json`.
