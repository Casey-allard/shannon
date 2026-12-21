# lq-p2-w13 — exact rational snapping / LP–MILP projection toolkit + half-grid rounding lemma

**Pod:** `pod2_torus_highd` · **Agent:** `lq-p2-w13` · **Tree:** `tree-cf3b9aaf4be9b9c1` · **Shared task:** `task-23`

All artifacts in this directory only. Python runs used
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No `__pycache__`, binaries or temp files are left; only UTF-8 Python/JSON/TXT/MD files.

## 1. Main mathematical result: half-grid rounding lemma

**Lemma (half-grid rounding).** Let `X = {x_1,...,x_M} ⊂ (R/(7/2)Z)^d` satisfy the cyclic
`L∞ ≥ 1` condition. Define coordinatewise

  `R(x)_k = floor(2 x_k + 1/2) mod 7  ∈ Z_7`.

Then `R(X)` is a zero-conflict `Z_7^d` code of the same cardinality `M` (for every pair
there is a coordinate with cyclic `Z_7` distance `≥ 2`).

**Proof.** Scale the torus by 2: circle `R/7Z`, threshold `2`. Fix a pair. Pick a
coordinate `k` where its shorter circular difference is `δ ∈ [2, 7/2]` (possible since
cyclic `L∞ ≥ 1` means some coordinate circular distance `≥ 2`; the shorter arc is at most
`7/2`). Choose lifts `A = 2x_{i,k} + 7t`, `B = 2x_{j,k}` with `A - B = δ` (or swap
`i,j`). Let `ρ(u) = floor(u + 1/2)`. It is monotone and `ρ(u+m)=ρ(u)+m` for every
integer `m`, hence for `u ≥ v`

  `floor(u-v) ≤ ρ(u) - ρ(v) ≤ floor(u-v) + 1`.

Here `u-v = δ ∈ [2, 3.5]`, so `ρ(A) - ρ(B) ∈ {2,3,4}`. Also
`ρ(2x_i+7t)=ρ(2x_i)+7t`. Every integer in `{2,3,4}` has cyclic distance
`min(r, 7-r) ≥ 2` in `Z_7`. Thus coordinate `k` separates the rounded pair. ∎

**Corollary.** `M_max((R/(7/2)Z)^d) = α(C_7^{⊠d})` exactly. Rounding gives `≤`; the
embedding `v ↦ v/2` of a `Z_7^d` independent set gives `≥`. Consequently:
- continuous-torus packings cannot beat the same-dimensional discrete `Z_7^d` record;
  any valid float packing of size `M` certifies at most the same `M` as a discrete code;
- exact snapping of a valid configuration is trivial at denominator `Q=2` (even when its
  exact margin is 0); the general `1/eps`-margin rounding guarantee below is a strictly
  weaker statement.

Independently checked by the Pod-2 lead: exhaustive grid check `841400` pairs `0`
violations, random real pairs `0/200000`, algebraic proof checked
(`agents/lq-pod2/rounding_lemma_check.py`, `rounding_lemma_verification.json`).

## 2. Toolkit API (`snap.py`, stdlib + numpy/scipy)

Exact certification path uses only `int`/`Fraction`; floats are interpreted as exact
IEEE-754 dyadic rationals (`Fraction.from_float`).

| function | purpose |
|---|---|
| `exact_margin(points, d=None, period=PERIOD)` | exact cyclic `L∞` min separation / margin (`Fraction`), exact common-denominator integer grid, conflict pair |
| `certified_float_margin(points)` | float64 min separation + rigorous rounding error bound `16·2^-53·T`; also cross-checks against exact dyadic margin |
| `round_points_to_grid(points, Q)` | exact nearest-grid rounding `Y = floor(Qx+1/2) mod P`, `P=7Q/2`, `Q` even (exact integer arithmetic) |
| `verify_grid(Y, Q)` | exact integer-grid cyclic check (`min_sep ≥ Q`) |
| `snap_round_to_exact(points, Q0=2, max_iters=64, auto_start=False)` | iterate `Q` upward (doubling) until exact verification passes; records every attempt; `guaranteed_Q = even ceil(1/eps)` |
| `separation_pattern(points)` | per pair chooses active coordinate, orientation, wrap lift `shift∈{-1,0,1}` |
| `solve_separation_lp(points)` | HiGHS max-margin LP on fixed pattern, variables `y_{i,k}∈[0,T]`, `m∈[0,T/2]`, constraints `m ≤ y_u−y_v+shift·T ≤ T−m`; sparse `A_ub` |
| `recover_rational_from_lp(y_float, M, dim)` | `Fraction.limit_denominator` over increasing bounds + exact full verification |
| `lp_and_recover(points)` | pattern → LP → rational recovery (fallback: snap certified LP vertex) |
| `milp_pack(d, M, Q, target_sep=None, maximize_margin=False, time_limit=None)` | direct integer MILP via `scipy.optimize.milp` (HiGHS): `M·d` integer coords, `4·d·M(M−1)/2` binaries (`z±,w±`), centered big-M constraints `target ≤ D+Pw ≤ P−target`; optional origin symmetry fix (WLOG by translation); optional grid-margin maximization |
| `grid_witness` / `witness_from_fractions` | build `WITNESS_FORMAT.md` `continuous_torus` JSON |
| `check_bound`, `to_jsonable` | exact `M > baseline^d`, threshold lookup, JSON conversion |

**Rounding-with-margin guarantee.** If exact dyadic inputs have `min cyclic L∞ ≥ 1+ε`
with `ε>0`, nearest-grid rounding at even `Q` moves each coordinate by at most `1/(2Q)`;
for any pair and coordinate, cyclic distance changes by at most `1/Q`. Hence every
`Q ≥ 1/ε` gives exact `min cyclic L∞ ≥ 1+ε−1/Q ≥ 1`; the code computes
`guaranteed_Q = even ceil(1/ε)` and iterates doubling until exact verification passes.
Stronger, by the lemma above, `Q=2` always passes for every valid input.

**MILP scaling limits (documented in module).** Binary variables `= 4·d·M(M−1)/2`,
rows `≈ 6·d·M(M−1)/2 + M(M−1)/2`:
`M=10,d=5 → 900 binaries`; `M=20,d=5 → 3800`; `M=40,d=5 → 15600`;
`M=367,d=5 → 1,343,220` (intractable directly). Use direct MILP only for `M ≤ ~40`
low-d or local patches; large `M` needs relaxation + rounding or pattern LP. With the
origin fix, `d=2,M=9,Q=2` solves in ~1.5–2.8 s; `d=2,M=10,Q=2` hit a 20 s time limit
with no incumbent (not an infeasibility claim).

## 3. Files

| file | content |
|---|---|
| `snap.py` | reusable toolkit (above) |
| `test_snap.py`, `test_output.txt` | 20 exact unit tests incl. passing + intentionally failing fixtures |
| `apply_d5.py`, `apply_d5_output.txt` | mapped d5 seed snap + LP diagnostic |
| `run_demo.py`, `run_demo_output.txt`, `demo_results.json` | jittered valid packings, MILP demos, scaling table |
| `scan_candidates.py`, `candidate_scan.json`, `candidate_scan_output.txt` | read-only scan of w09–w12 outputs + snap attempts |
| `apply_candidates.py`, `apply_candidates_output.txt`, `real_candidates_snapped.json` | exact witnesses for w10 M=1118 candidates |
| `witness_d5_M367_mapped.json` + `verify_*` | mapped d5 seed exact rational witness + receipts |
| `witness_w10_seed1118_best_d6_M1118.json` + `verify_*` | snapped valid w10 float candidate (non-record) |
| `witness_w10_seed1118_jammed_rescued_d6_M1118.json` + `verify_*` | snapped invalid-but-rescued w10 float candidate (non-record) |
| `lp_d5_pattern.json` | d5 367-point pattern LP result + recovered rational point |

## 4. Test output summary

`test_snap.py -v` → **Ran 20 tests in 2.732s — OK** (exit 0). Full log in
`test_output.txt`. Coverage:
- exact margins pass (unit square, Fractions/strings, d5 seed) and intentionally fail
  (near-conflict `99/100`, duplicate, out-of-range);
- certified float error bound (`eps_certified_lower > 0.199` on 1.2-square, `<0` on 0.999);
- rounding guarantee, guaranteed-Q pass, recorded doubling attempts, odd-Q rejection;
- intentionally failing snap fixture (`0.5` separation never passes), LP rationalization
  failure fixture, bad witness rejected by shared tool;
- separation-pattern LP recovery (`max_margin_float = 1.75`, exact `7/4` recovered);
- MILP feasible `d2 M4 Q2`, `d2 M6 Q2`, positive margin `d1 M3 Q6 target 7` → `7/6`,
  intentionally infeasible `d1 M4 Q2` (HiGHS status 2, `infeasible_certified=true`),
  bad-target fixture;
- mapped d5 seed: exact margin `1` (L=2), snapped at Q=2 in 1 attempt,
  `pod2_exact.verify_torus` OK min_sep `1`, `check_bound` M=367<368 (non-record).

## 5. Results on real candidates

### Mapped d5 seed (367 points ×1/2)
- exact margin `1` (`L=2`, float64 dyadics exact margin `1`);
- `snap_round_to_exact(Q0=2)` passes on attempt 1 at `Q=2`; grid equals `raw mod 7`;
- witness `witness_d5_M367_mapped.json`, **sha256
  `826024d052c555553d14bbc90b77a08bc9c9f3b8202b197a7950679d5a285487`**;
- `pod2_exact.verify_witness_file`: `ok=true`, min_sep `1`, sha256 match;
- `checks/verify_lower_and_quantum.py --witness`: exit 0, `ok=true`, `accepted=true`
  (`verify_d5_M367_mapped_campaign_checks.json`);
- `check_bound(367,5)`: root `3.257865966783516`, `beats_certified_baseline=false`,
  `meets_threshold=false` (threshold 368). **Non-record validation artifact.**
- Separation-pattern LP on all `67,161` pairs (`M=367,d=5`, `1836` vars, `402,966` nnz):
  HiGHS optimal, `max_margin_float = 1.0` (first-order jammed; LP value numerical),
  recovered rational point with exact margin `1`, max denominator `2` (denom bound 4
  sufficed); elapsed 32.6 s. Receipt `lp_d5_pattern.json`.

### Same-pod read-only candidate scan (w09–w12, 59 files, 263.95 s)
`candidate_scan.json`, summary:
- **No M ≥ threshold exact witness was found or saved** (`record_witnesses: []`).
- `lq-p2-w10/exp_seed1118/best_X.npy` (M=1118,d=6): exact torus min sep `1` (valid);
  snap Q=2 OK. Witness `witness_w10_seed1118_best_d6_M1118.json`, sha256
  `89da10d143942c86a438ae7d8acb2cc4ebf69f1dd37b029d73cc46540e1506ca`, shared tool
  verify OK min_sep `1`, campaign checker `ok/accepted=true`; M=1118 < d6 threshold
  1198 (equals old record) → **non-record**.
- `lq-p2-w10/exp_seed1118/jammed_X.npy` (M=1118,d=6): exact input min sep
  `1097179676575409/1125899906842624 ≈ 0.974491` (**invalid input**, <1); rounding to
  Q=2 lands on an exact valid grid packing of the same size. Witness
  `witness_w10_seed1118_jammed_rescued_d6_M1118.json`, sha256
  `5bed44c1d850651fb2f5f83a0d3b64bf19279ec6b065485170601bcd8132cc47`, shared tool +
  campaign checker OK; non-record. Illustrates rounding can rescue slightly-infeasible
  float states but no guarantee applies.
- `lq-p2-w10/exp_sobol1198_s12/{best,jammed}_X.npy`, `tmp_X1198_b20.npy`
  (M=1198,d=6, threshold size): float min sep `0.6556–0.7000`, exact margin `<0`;
  snapping Q=2..256 failed to land on a valid packing → **no witness**.
- `lq-p2-w11/c0_lattice_3969_float.npy` (M=3969,d=7): decoded float min sep `0.5`
  (`normalized_0_7_div2` gives `0.25`); int version `/12` corresponds to period 42 and
  min sep `0.5` → invalid, snapping failed. Other w11 JSON `Gs` are tiny bases (M=2/4
  valid, non-record).
- `lq-p2-w12`: `cache_d3_M33.npy` (M=29,d=3) and `cache_d3_M33_milp.npy` (M=31,d=3)
  valid and snap Q=2 OK; `cache_d4_insert_best.npy`/`cache_d4_seed_compressed.npy`
  (M=108,d=4) valid/snap OK; `cache_d4_compressed.npy` (M=108,d=4) has exact min sep
  `<1` but Q=2 rounding rescues to valid grid; all below thresholds (d3 not in table,
  d4 threshold 113) → non-record.
- `lq-p2-w09`: ckpt inflate npy M=367,d=5 float min sep `0.2787/0.2813` (<1) and
  `cover_top_candidates.npy` M=20,d=5 min sep `0.067` — invalid; exact witness
  `witnesses/torus_d5_M367_seed.json` is valid M=367,d=5 (below 368) and was
  re-verified by the shared tool.

## 6. Jitter and MILP demos (`demo_results.json`)

- Jittered valid packings on `{0,1.2,2.4}^d + U[-0.02,0.02]^d` wrapped mod 3.5:
  d=3 M=27 exact margin `0.06620`, d=4 M=81 margin `0.06477`, d=5 M=243 margin
  `0.06151`; all snapped at `Q=2` on first attempt, exact grid min_sep `≥ 1`, and
  `pod2_exact.verify_torus` OK. (Consistent with the half-grid rounding lemma.)
- MILP: `d2 M9 Q2`: ok, optimal, 288 binaries/540 rows, 2.8 s, min_sep `1`;
  `d1 M3 Q6 target_sep=7`: ok, optimal, min_sep `7/6`, 0.08 s;
  `d1 M3 Q12 maximize_margin`: ok, optimal, grid margin `7/6`, 0.15 s;
  `d2 M10 Q2` with 20 s time limit: status 1 (time limit), no incumbent — not
  certified infeasible. `d1 M4 Q2`: certified infeasible (status 2) in unit tests.

## 7. Commands

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd .../runs/round1/pod2_torus_highd/agents/lq-p2-w13
$PY -B -W error test_snap.py -v
$PY -B -W error apply_d5.py
$PY -B -W error run_demo.py
$PY -B -W error scan_candidates.py
$PY -B -W error apply_candidates.py
$PY -B -W error ../../../../../../checks/verify_lower_and_quantum.py --witness witness_d5_M367_mapped.json
```

## 8. Status / blockers

- **Status:** `proved (written proof)` for the half-grid rounding lemma and
  `M_torus(d)=α(C7^{⊠d})`; `computer-assisted (exact arithmetic)` for the toolkit,
  unit tests, mapped d5 snap, LP/MILP demos, and read-only candidate snap results.
- **No new lower-bound record** is claimed: no M ≥ threshold configuration was snapped.
  Record witness count: 0. All non-record exact witnesses are explicitly labelled.
- **Blockers/limits:** direct MILP binary count is quadratic in M (scaling table in
  `demo_results.json`); M=1198 w10 candidates were numerically far from valid
  (`minsep≈0.69`) and did not snap; `d2 M10 Q2` MILP exceeded 20 s. Continuous-torus
  search is structurally dominated by same-d discrete Z7^d codes via the lemma.
- Closed buckets 1–37 are untouched; this is purely a constructive lower-bound toolkit
  and exact witness verification, with no upper-bound/spectral proposal.
