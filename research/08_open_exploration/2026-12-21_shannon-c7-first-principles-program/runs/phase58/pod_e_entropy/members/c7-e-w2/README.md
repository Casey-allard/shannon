# c7-e-w2 — Phase 58: Hessian-vector / ray finite differences of R_phi at C1 — no interior dip below vertex; second-difference estimates h-dependent

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-233`) |
| Target | Hessian-vector/random-direction finite differences of Rphi at C1 δ0 boundary and sparse mixtures interior; estimate negative curvature; move along negative-curvature directions; seek lower/interior dips; report accuracy/coverage |
| Status | **no lower Rphi/interior dip found** — vertex verified `Rphi=.4296827911491468`, `R2=.2614514876514911`; all342 one-sided rays have positive first slope (min slope `6.44976` at g=182) and rise to ~1.35 at t=.5 (return to baseline at t=1); 32/64 interior sparse-mixture directions give negative quadratic D² estimates, but h-ladders show severe h-dependence/nonsmooth artifacts; line searches along negative directions never beat vertex. **Best remains vertex; no below-n9/Rphi≤0.** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_hessian.py`, `outputs/01_hessian.json` |

---

## 0. Evaluator / vertex verification

Exact vectorized 343-coset conditional-collision evaluator from Phase48
(reused/independent code): C1 vertex q=δ0 gives **Rphi
`.4296827911491468`, R2 `.2614514876514911`**, matching baseline.
Evaluator cost ~0.006 s/q; all work ~45 s.

## 1. All342 one-sided rays from δ0

Ray `q(t)=(1−t)e0+t e_g`. With h=1e−3, evaluate f(0),f(h),f(2h) and form
`slope=(−3f0+4f1−f2)/(2h)`, `D2=(f2−2f1+f0)/h²` for Rphi and R2.

- **All342 rays have positive first slope** in Rphi: minimum slope
  `6.44976` at g=182; most rays slope larger. No first-order descent ray.
- At h=1e−3 all342 quadratic D² estimates are negative, most negative
  **g=7, D²_Rphi≈−1462.17**; R2 D² usually negative small.
- **However h-ladder at g=7 is nonconvergent:** D²_Rphi =
  `−13900.2` (h=1e−4), `−2860.9` (5e−4), `−1462.2` (1e−3), `−749.8`
  (2e−3), `−?` (4e−3). Slope also varies (11.72→10.12→9.42→8.71).
  This is consistent with φ(C) kinks at `C=1/m`/nonsmooth upper boundary
  and finite-difference truncation, **not** a reliable analytic Hessian
  eigenvalue. Treat negative D² signs as finite-difference indicators only.
- Ray profiles (top negative-curvature g=7,42,189 and min-slope g=182,
  t=0,.001,.005,.01,.02,.05,.1,.2,.5,1):
  Rphi rises from `.429682791149` at t=0 to ~`.438–.44` at t=.001,
  ~`.66–.82` at .05–.1, peaks ~`1.35` at t=.5, and returns to baseline
  `.429682791149` at t=1. **No interior minimum below vertex; endpoints
  are minima.**

## 2. Hessian-vector / random directions at sparse mixtures

Interior mixtures: 32 sparse probability vectors on 2/3/5 cosets —
two-coset `{0,g}` with t=.25,.5,.75 for g=1,2,3,5,10,50,123,342, plus
random Dirichlet 3-support (4) and 5-support (4). All base Rphi are larger
than vertex; minimum base Rphi among tested mixtures .930223 (> vertex .429683).
For each mixture, two random sum-zero tangent directions:
- **support** (tangent supported on active cosets) and
- **global** (full343 dense random tangent, scaled so q±hv>0).

64 finite-difference directions at h=min(1e−3, .02·step-to-boundary):

- **32/64 directions give negative quadratic D²_Rphi**, min D²
  `−258.56` at mixture rand5_3 support tangent; max D² `+4.53e6` on a
  global tangent with tiny h≈7.5e−5. Magnitudes vary strongly with
  tangent sparsity/h and are dominated by near-kink curvature; not
  credible continuous Hessian values without analytic resolution.
- Line searches along every negative-D² direction (both signs, feasible
  step to simplex boundary, 11-point grid) produced **no Rphi below the
  vertex baseline**; best found value remains vertex
  `.4296827911491468` (no interior dip; many interior points are 1.0+).
- No Rphi≤0; no below n9 `.429682791149`; no below vertex; no new lower
  Rphi candidate.

## 3. Accuracy / limits

- φ(C) is piecewise smooth with kinks at C=1/m; finite differences of
  second order at boundary/mixtures are sensitive to h and kink crossing;
  h-ladders do not converge to a stable Hessian value. Negative D² signs
  are reported as numerical indicators, not proof of true negative
  curvature/eigenvalues.
- One-sided boundary rays cannot use central differences for negative t
  (infeasible); used forward second differences. General tangent
  differences `e_g−e_h` are not feasible one-sided from δ0 unless one
  subtracts from e0; only feasible directions were evaluated.
- Coverage: all342 δ0 rays; 32 sparse mixtures×2 random tangent types=64
  directions; line searches along negative directions; ~45s. No
  exhaustive Hessian spectrum/analytic derivative; no rigorous interval
  accuracy; no exact certificate; no all-n proof; no unconditional Theta
  claim; EOH out of scope; corridor unchanged.

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase58/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_hessian.py
```

| file | content |
| :--- | :--- |
| `scripts/01_hessian.py` → `outputs/01_hessian.json` | 343-coset exact evaluator; all342 ray slopes/D²/profiles/h-ladder; 32 sparse mixtures×2 tangent directions Hessian finite differences; negative-direction line searches; best dip |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 5. Handoff

- **No lower Rphi/interior dip found; vertex `.4296827911491468` remains
  best.** All342 rays have first slope>0 and profiles rise; negative
  quadratic D² estimates all342 at h=1e−3 are h-dependent/nonconvergent
  (g7 ladder −13900→−750), so not proof of reliable negative curvature.
- Interior 32/64 directions show negative finite-difference D² (min
  −258.6) mixed with huge positive artifacts; line searches along
  negative directions never beat vertex; all base mixtures >1.0.
- No below-n9/Rphi≤0; no exact Hessian/analytic proof; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
