# Phase 25 / Pod S / worker `c7-s-w1` — n=2 degree-5 Handelman LP checkpoint

**Write scope:** only `runs/phase25/pod_s_spectral/w1_handelman_d5/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line (bounded checkpoint)

**Degree-5 orbit data generated and LP assembled/attempted. Training LP was feasible, but held-out test fails badly → NOT a certificate.** No Farkas/max-slack (training LP feasible). Degree5 remains unresolved; no finite-only Θ claim.

## 1. Degree-5 orbits (`outputs/deg5_orbits_meta.json`, `deg5_orbits_members.npz`)

- Generated all monomial orbits degree5 under G2 order392 using anchored-at-0/H0 DSU + translations.
- **7639 orbits; raw members 2,869,685** (sum verified). Counts degree0..5 `[1,1,10,73,808,7639]`; cumulative columns **8532**.

## 2. Degree≤5 orbit-sum LP (`outputs/02_n2_d5_lp.json`, `n2_d5_Ab.npz`)

True P2 face: uniform p0 verified `max|Wp0−θ⁻²1|=2.78e−17`, B=nullspace(W) dim24, correct indicator target (Phase24 fixes). Samples: 80 train +20 held-out positive true-face points.
- A shape100×8532; assembly time **218.65 s** (degree5 2.87M members/point).
- rank(A_train)=**80** (=M_train, underdetermined; sv_max12.7469, sv_min1.17e−7).
- HiGHS LP `c≥0, Ac=b` on training80: **optimal feasible**, objective0, time41s.
- Train residual `6.66e−16`; nonzero coefficients **80**.
- **Held-out residual max = 0.000714351417** (not zero). Thus the feasible vector only interpolates the80 training points; it is **not** a polynomial-identity Handelman certificate on P2. Because train LP feasible, no Farkas dual or max slack was computed.

## 3. Status/interpretation

- Phase23 degree3/4 LPs were infeasible; degree5 training LP is feasible only because rank=80=M_train; held-out failure shows insufficient constraints/underdetermination. A valid test requires substantially larger M (rank needs to saturate invariant subspace) and reassembly (A-build ~3.6 min); not completed at wrap. Degree5 is **inconclusive**, not a proof of certificate or infeasibility.
- No actual certificate, no rigorous dual; all numeric; no finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_deg5_orbits.py` — degree5 orbit generation (~4 s).
- `scripts/02_assemble_d5_lp.py` — lower-degree orbit regeneration, A assembly (~219 s), LP; saves A,b.
- `scripts/q2_lib.py` — true n2 L evaluator.
- `outputs/deg5_orbits_meta.json`, `deg5_orbits_members.npz`, `n2_d5_Ab.npz`, `02_n2_d5_lp.json`, `summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
