# HANDOFF — Navigation & Durable Traps for $\Theta(C_7)$

[GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth for Shannon results, instructions and [project history](https://github.com/Casey-allard/shannon/commits/main/). Follow the [sync and verification procedure](docs/SHANNON_WORKFLOW.md#sync-and-verify) at entry and after each result. Start from the [active decision](docs/RESEARCH_BOARD.md).

**Start with the [research board](docs/RESEARCH_BOARD.md) and [live state](memory/WORKING_STATE.md).** Codex coordinates integration and delegates specific reviews through `agy`.

> **Currency (2026-12-23):** Live state lives in [`memory/WORKING_STATE.md`](memory/WORKING_STATE.md), full domain map in [`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md), open seams in [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md), strategy in [`PLAN.md`](PLAN.md). Previous snapshot: [`docs/archive/HANDOFF_2026-12-18.md`](docs/archive/HANDOFF_2026-12-18.md).

## 0. Verify Before Trusting Any Summary

```bash
git fetch origin main
git status --short --branch
python3 -B scripts/shannon_turn.py
python3 -B scripts/research_index.py --check
python3 -B scripts/atlas_query.py --check
```

## 1. Durable Traps (Never Repeat These Mistakes)

- **Never propose a mechanism without querying BOTH `atlas_query.py` and `archive_search.py`.** Chunks 21–27 rediscovered `Lemma C1`, `Thm S42`, `B_0`-leakage, and `F_p` Haemers because the archive wasn't checked first.
- **Finite quantum/SDP bounds are NOT asymptotic $\Theta(C_7)$ bounds.** Exact-$\mathbb{Q}$ $\alpha_q(C_7^2)=10$ and $\alpha_q(C_7^3)\le 35$ (Bucket 49) are real breakthroughs, but do not yet bound $\lim_{d\to\infty} \alpha(C_7^d)^{1/d}$. Likewise `sqrt(VSC(C_7^2))`, `Phi_2(vartheta)`, and `m3(3/5)` are not $\Theta$ bounds.
- **Never trust a single low-accuracy SDP solve.** `SCS` at `1e-5` has produced false `optimal` statuses on infeasible LMIs here. Always cross-check with `CLARABEL` (`1e-9+`), exact `Fraction`, `HiGHS`, or `SymPy`.
- **The 7th-vertex jump direction:** At `x = 3.25884`, `0.102996` is a **lower bound** on the complement jump $\bar j$, not an upper bound (allowed range $[\log_2(7/(2x)), \log_2(7/6)]$).
- **Exact `Q_d = 0, B_0 = 0` assumes $|I| = \vartheta(C_7)^d$,** which is impossible in `CubicBounds.lean`. Any valid upper bound must handle nonzero $B_0$-leakage at $(\vartheta-\varepsilon)^d$ (or work directly on $\mathcal{P}_n$ for Seam `S1`).
- **Local KKT points on `m_n(s)` are not global minimizers.** `C1 < 0` local KKT points exist above the product line; the `F6` window excludes `u_1` (`(u_1, 0.6]`).
- **Linear $P_\lambda$ curve-fitting fails near $\lambda \to 0^+$** (Buckets 36, 47), and tuning a 7-vertex curve cannot establish global $\boxtimes$-closure across all graphs.
- **Avoid heavy local dense `float64` matmuls or parallel subagent compute on macOS** — the host crashed twice earlier; use single-threaded env vars locally (`< 40 MB` RAM) or send large SDPs/SAT to remote `wick`.

## 2. Quick Reference Links

- Concept atlas (8 domains): [`docs/MATHEMATICAL_ATLAS.md`](docs/MATHEMATICAL_ATLAS.md)
- Open seams and the S5 closeout & cross-angle matrix: [`docs/SYNTHESIS_PLAYBOOK.md`](docs/SYNTHESIS_PLAYBOOK.md)
- Machine-readable obstruction matrix: [`docs/OBSTRUCTION_MATRIX.json`](docs/OBSTRUCTION_MATRIX.json)
- Full campaign index: [`research/README.md`](research/README.md)
- Decisions & history: [`DECISIONS.md`](DECISIONS.md) · [`docs/archive/`](docs/archive/) · [`memory/archive/`](memory/archive/)
