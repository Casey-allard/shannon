# c7-e-w2 — Phase 18: direct `n=3` u1-face optimization of `R_J` / `R_full` — minimum remains H `.0812512111`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-123`) |
| Target | direct optimization/search for `R_J≤0` or `R_full≤0` on `n=3` u1 face (dim218); affine nullspace/LP vertices/SLSQP/Powell/coordinate/random mixtures from H, LP vertices, interior .99H+.01uniform |
| Status | **negative-coverage** — no `R_J≤0` or `R_full≤0`; minimum of both remains H u1 `+.0812512111`; all tested mixture/optimization points ≥H; right slopes at H positive; interior projected-gradient search moves toward H but not below |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_face_opt.py`, `outputs/01_face_opt.json` |

---

## 0. Face parameterization / evaluators

`P_3` at `s=u1`: `W_3 p=theta^{-3}1`; `rank(W_3)=125`, nullity
`218=7^3−5^3`; SVD nullspace `N∈R^{343×218}`, `W_3 N=0`; every point
`p=H+Nz` (sum preserved). `R_J=Σ_i−ln(E C_i)−target` from sequential
conditionals; `R_full=−ln C_full−target` with
`C_full=m^{-2}Σ_{x,y}p_xp_y²W_xy²`; `target=3Λln(1/u1)`, `Λ=E_q[a]/3`.
Checks: H u1 `R_J=R_full=.0812512111`, `E C=[.587847,1,1]`; uniform n3
`2.11079823`; p1³ `.61499971`; p1⊗p2 `R_J=.43969643,R_full=.46591458`;
interior `.99H+.01uniform`: `R_J=.10319999,R_full=.09323800`.

## 1. Search results

- **Base points (15):** H, uniform, interior `.99H+.01uniform`, p1³, p1⊗p2,
  10 random n3 LP vertices. Then **80 random convex mixtures** (60 arbitrary
  convex combinations of base points +20 biased-near-H mixtures
  `λH+(1−λ)q`, λ~U(.8,1)). All evaluated; **minimum remains H** for both
  `R_J` and `R_full`: `.08125121108865`.
- **No negative point:** `any_RJ_le_0=false`, `any_Rfull_le_0=false` among all
  evaluated mixture/optimization points.
- **Right slopes at H** along feasible mixture directions `(1−t)H+tq`
  (t=1e−4):
  - `R_J` slopes `1.8176–2.1912` (uniform 2.1912; p1³ 2.0486; p1⊗p2 1.9301;
    LP_0 1.8781; LP_3 1.8176). All positive.
  - `R_full` slopes `1.0892–1.2258` (uniform 1.1863; p1³ 1.1863;
    p1⊗p2 1.1863; LP_3 1.0892). All positive.
  - So H is a strict right-minimum along every tested feasible direction
    (finite one-sided slopes).
- **Convex-hull optimization (softmax over 10 base weights):**
  - SLSQP on `R_full`: `0.0812512120` (success, above H by 9e−13).
  - SLSQP on `R_J`: `0.0812612356` at iteration limit (above H).
  - Powell on `R_full`: `0.0812512111` (back to H value; `success=false` due
    xtol/iteration cap, value equals H).
- **Affine nullspace projected-gradient test at interior** `.99H+.01uniform`:
  finite-difference projected gradient of `R_full` onto the 218-dim nullspace
  has norm `9.1577` (max component `1.6676`); line search along `−g` reduces
  `R_full` from `.09323800` to `.08173124` (improvement `.01150676`), moving
  toward H boundary but **not below H**; endpoint min p ≈1.18e−6. No descent
  below H found in nullspace parameterization.

## 2. Coverage / limitations

- n=3 face evaluated at 15 base +80 mixtures, SLSQP/Powell over convex hull
  of 10 base points, one projected-gradient finite-difference optimization
  from interior. Full 218-dim nonlinear global optimization is not exhaustive;
  `R_J/R_full` may be nonconvex and H is a boundary kink (C2=C3=1).
- `R_full` is valid on `H−L` (Phase-17 correction), not ordered with R2;
  all tested points have `R_full` positive.
- No negative `R_J`/`R_full`; no exact rational counterexample; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase18/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_face_opt.py
```

| file | content |
| :--- | :--- |
| `scripts/01_face_opt.py` → `outputs/01_face_opt.json` | n3 face dim218 nullspace, base/mixtures/LP evaluations, slopes at H, SLSQP/Powell hull optimization, interior projected-gradient line search |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

## 4. Handoff to `c7-pod-e`

- **No `R_J≤0` or `R_full≤0`**; minimum both remains H u1
  `+.0812512111` (`R_J=R_full=.08125121108865`). Uniform n3 `2.11079823`;
  interior `.99H+.01uniform` `R_J=.10319999,R_full=.09323800`;
  p1⊗p2 `R_J=.43969643,R_full=.46591458`.
- **Slopes at H positive:** `R_J` 1.8176–2.1912; `R_full` 1.0892–1.2258
  (right directional derivatives along tested feasible directions).
- **Optimization:** random convex mixtures (80) all ≥H; SLSQP/Powell convex
  hull reach H `.08125121` not below; interior nullspace projected-gradient
  reduces `.093238→.081731` toward H only. No negative/dip below H found.
- Coverage limitation: not exhaustive over 218-dim face; H boundary kink
  (C2=C3=1); no exact rational counterexample; no finite-only Theta claim;
  EOH out of scope; corridor unchanged.
