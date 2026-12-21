# qd-p1-w20 — Round-2 Gap projection/operator report

Task-41 (tree `tree-a7e8c2de89848c9d`). All files under this directory only.

## Deliverables
- `PROJECTION_REPORT_R2.md` — full proof note, extensions, counterexample status, uniform-H check.
- `submission.json` — claim ledger.
- `scripts/rank_theorem_r2.py` + `outputs/rank_theorem_r2.json` — exact rational congruence inertia `(3,0,4)` of `A(C7)`, charpoly `(x-2)(x^3+x^2-2x-1)^2` check, tensor inertia `(3d,0,4d)`, equality construction `d=1..8`.
- `scripts/operator_counterexample_r2.py` + `outputs/operator_counterexample_r2.json` — exact rational `d=7` witness `w=(4,15,-5,15,0,5,10)` with `P_b=U^b|w><w|U^{-b}/616`, `S·1=(22/7)·1`, exact charpoly; `d=3` theta(C7) witness; other rational witnesses (e.g. `w=(0,-3,1,-2,-1,-1,-2)`, ratio `16/5`).
- `scripts/strip_graph_theta.py` + `outputs/strip_graph_theta.json` — θ(G_m) = m (m≤3), θ(C7)=3.317667… (m≥4).
- `scripts/strip_line_search.py` + `outputs/strip_line_search.json` — complex orthogonal-decomposition line search d=4..7, no feasible `3d+1` found.
- `scripts/strip_psd_effects_r2.py` + `outputs/strip_psd_effects_r2.json` + `.log` — w19 PSD-effect analysis (`T≈2.329<3`), general complex PSD search d=4..6 (no feasible T>3).

## Headline
- `Σ_b rank P_b ≤ 3d` **proved all d≥1** (inertia bound `α_p(C7)≤n0+min(n+,n-)=3`; exact inertia `(3,0,4)`, tensor `(3d,0,4d)`).
- `Σ_b P_b ≤ 3I` **false** for `d≥4` (rational `d=7` witness with `λmax=22/7>3`; `d=3` algebraic witness with `θ(C7)>3`).
- PSD effect extension: `0≤X_b≤I`, `X_b X_{b+1}=0` ⇒ `Σ Tr X_b≤3d` proved; without norm bound unbounded.
- No exact counterexample found to general strip `Tr V_P≤3` at d=4..7; w19 refutes only the all-subspace R2-B lemma and gives actual PSD-only `T≈2.329`.
- Uniform-H R2-B inequality unaffected by both w19 and our operator witness (the latter has trace `7≤21`).

Reproduce with pinned Python; see report §6. No `__pycache__`/`.pyc`/binaries.
