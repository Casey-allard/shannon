# lq-p2-w06 — Round 2: exact bounds/structure for d=5 (task-30)

Agent `lq-p2-w06`, pod `pod2_d5_push`, tree `tree-cf3b9aaf4be9b9c1`, shared task `task-30`.
Write scope: this directory only (`runs/round2/pod2_d5_push/agents/lq-p2-w06/`).

## Status: FINALIZED at Round-2 hard stop

The lead's hard stop arrived immediately after the exact upper-bound computation, before the
planned nonlinear algebraic construction searches could be run. Completed deliverable: rigorous
cheap upper bounds / window analysis for `alpha(C7^5)` with captured exact output. The
nonlinear-algebraic tracks (quadratic/cubic graphs, fiber-shift codes from d2/d3 records,
nonlinear affine-coset selection) remain **unfinished/not tested**, not negative results.
**No zero-conflict M>=368 witness was found or claimed**, so no shared-verifier witness run applies.

## Exact rigorous upper bounds (`outputs/upper_bounds_d5.json`, `upper_bounds_d5.py`)

All certified inequalities use `fractions.Fraction` only (no float verdicts).

- `theta(C7) = 7 cos(pi/7)/(1+cos(pi/7))` is the largest real root of `p(x)=x^3+7x^2-49x+49`
  (p(3)=-8<0<p(4)=29, p'(x)=3x^2+14x-49>0 on [3,4]). Exact rational bisection (140 steps)
  isolates theta and bounds theta^k by rational interval arithmetic.
- `theta(C7^5) = theta(C7)^5` (multiplicativity of Lovasz theta under strong product):
  interval endpoints round to **401.94265850107064**, exact rational interval lies strictly
  between 401 and 402, hence **alpha(C7^5) <= floor(theta^5) = 401**.
- Other cheap rigorous bounds:
  - cube/volume packing: `7^5/2^5 = 16807/32 = 525.21875` -> **<= 525**;
  - clique-coclique / fractional clique cover (`omega(C7^5)=2^5=32`, vertex-transitive,
    `chi_f=|V|/omega`): same exact `16807/32` -> **<= 525**;
  - Hoffman ratio bound: degree `3^5-1=242`, `lambda_min(C7^5)=(-2cos(pi/7))^5`,
    exact rational interval gives **<= 1223** (weaker);
  - coordinate-slice bounds: slices along k coordinates are independent in `C7^k`:
    using known exact `alpha(C7^2)=10`, `alpha(C7^3)=33`: k=1 `3*7^4=7203`,
    k=2 `10*7^3=3430`, k=3 `33*7^2=1617`, k=4 `7*floor(theta^4)=7*121=847`.
    (theta-only variants: 7203, 3773, 1764, 847.) `theta(C7^4)` exact interval floors to 121.
- **Window:** current explicit record 367, target 368, rigorous ceiling 401 ->
  integer window **[368, 401]** (34 values). 368 lies 33 below the theta floor; 368/theta^5
  ~ 0.9156, 368/volume ~ 0.7007. No cheap bound closes the window; existence of M>=368 remains open.

## Method / commands

Environment: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

```
python3 -B -W error upper_bounds_d5.py
```
Captured output is summarized in `outputs/upper_bounds_d5.json`; console output:
`theta_powers_floor = {1:3, 2:11, 3:36, 4:121, 5:401}`, `upper_bounds_integer =
{theta:401, volume:525, clique_coclique:525, hoffman:1223, slice_k4_theta:847}`,
`window = [368,401]`.

## Structural observations on the seed (exploratory, not a certified result)

Read-only inspection of `seeds/d5_M367.txt` (M=367): slice counts per coordinate are balanced
(e.g. coord0: 54,52,54,53,52,52,50; all coordinates range 48..56); the set is not a union of
cosets of any subgroup (367 is prime) and shows no obvious linear symmetry; pair differences
avoid `{-1,0,1}^5\{0}`. These are descriptive only.

## Files
- `upper_bounds_d5.py` — exact root isolation and bound computation.
- `outputs/upper_bounds_d5.json` — captured exact bounds/window.
- `submission.json` — finalized submission (status `computer-assisted (exact arithmetic)`).
- `README.md` — this file.
No binaries, temp files, `__pycache__`, or `.pyc`.
