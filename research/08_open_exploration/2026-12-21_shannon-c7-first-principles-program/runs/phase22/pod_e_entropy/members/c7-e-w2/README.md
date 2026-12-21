# c7-e-w2 — Phase 22: wider targeted R_J search — 449 points, no negative / no below-H

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-134`) |
| Target | wider face search for `R_J≤0` or below-H `.08125121`: random LP vertices/mixtures, deformed H directions, non-product n6 mixtures, higher-support vertices, other window s; exact evaluator |
| Status | **negative-coverage** — 449 points; `any_R_J_le_0=false`; `below_H=false`; minimum remains H u1 `+.08125121108865`; no new lower point |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_wider_rj_search.py`, `outputs/01_wider_rj_search.json` |

---

## 0. Evaluator / search coverage

`R_J=Σ_i−ln(E C_i)−nΛln(1/s)` via sequential conditional rows
`q_i(·|x,y_<i)` from `K_x(y)=p_yW_xy/m`; `Λ=E_q[a]/n`; exact prefix recursion
with all positive-probability prefixes. Search (449 points):

- **u1 n3:** 120 random LP vertices of `{p≥0: W_3p=theta^{-3}1}`, 120 random
  convex mixtures of base points/LP vertices, 80 deformed-H directions
  `(1−t)H+tq` with `t` log-uniform `1e−4..0.9` and `q` random face point,
  plus base H, uniform, p1³, p1⊗p2.
- **u1 n2:** 80 random LP vertices, 30 random convex mixtures, plus p2/p1².
- **other window s:** Hdef (`p_H`) at s=.56,.57,.58,.59,.6; n3 minimizer grid
  candidates at s=.56,.58,.60; n2 minimizer grid entries in `[u1,.6]`.
- **non-product n6:** mixture `λ H×H+(1−λ)H2×H2` (`H2=ker((1,2,4)·x)`) for
  λ=.8 and .5, evaluated by raw-W sequential prefix recursion (p_y once).
- Not included here: n1 points recomputed (known p1 `.20499990` from Phase 17),
  p1⁴/p2²/S20² products, full n4/n5/n6 face optimization; nonexhaustive.

## 1. Minima

- **Overall minimum:** H u1 `R_J=+.08125121108865` (`R_J/n=.0270837370`,
  `E C=[.5878471828,1,1]`), unchanged known min. `any_R_J_le_0=false`,
  `below_H=false`, no below-H point.
- **Min by n (this run):** n2 `.1921703130` (`n2_grid_s0.60`, `EC=[.811701,.882882]`,
  `/n=.09608516`); n3 H `.0812512111`; n6 nonproduct λ=.8 `.5149663211`
  (`/n=.08582772`). n1 not re-run (known p1 `.20499990`).
- **Other s:** Hdef R_J: s=.56 `.09003440`, .57 `.10805604`, .58 `.12685084`,
  .59 `.14638481`, .60 `.16662106`; all positive. n3 grid: .56
  `.43176791`, .58 `.28041472`, .60 `.25273391`. n2 grid min `.19217031` at .60.
- **Non-product n6 mixtures:** λ=.8 `R_J=.5149663211`, `R_J/n=.08582772`,
  `EC=[.507745,.785630,.926380,.531042,.920563,.989483]`; λ=.5
  `R_J=.7481359640`, `/n=.12468933`. No negative/below-H; both >H.
- **Higher-support LP vertices:** 120 n3 random LP vertices all R_J≥H
  (min overall H); max support among sampled vertices is high, no lower norm
  point. `R_J` values stored per point in JSON.

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase22/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_wider_rj_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_wider_rj_search.py` → `outputs/01_wider_rj_search.json` | exact-prefix R_J evaluator; 449 points across n2/n3/n6/other s; minima/coverage |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 3. Handoff to `c7-pod-e`

- **No negative or below-H R_J** in 449 points; `any_R_J_le_0=false`,
  `below_H=false`; min remains H u1 `+.0812512111`.
- **New coverage:** 120 n3 LP vertices +120 n3 mixtures +80 deformed-H; 80 n2
  LP +30 n2 mixtures; Hdef s=.56-.60, n3/n2 grid other s; non-product n6
  λ=.8/.5; all positive.
- **Non-product n6 R_J:** λ=.8 `.51496632` (`/n=.08582772`), λ=.5 `.74813596`.
  Hdef s=.56 `.09003440` is smallest new-window value; n2 grid min `.19217031`.
- Nonexhaustive; n1/products not re-run here; no exact rational
  counterexample; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
