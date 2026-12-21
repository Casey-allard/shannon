# p6_w06 — Unified Graph & Co-Homomorphism Poset Harness

Reusable, self-verifying Python library and CLI ([poset_harness.py](poset_harness.py)) for the 11 core graphs
`{K2, Kbar_2, Kbar_3, Kbar_4, P6, C5, C7, Cbar7, C9, Pet, G27}`
(plus gate-v7 calibration extras `{P3, C4, Cbar9, Petbar}`).

Not a candidate upper bound (`is_candidate: false`, `gate_passed: false`). Built for Pod 6 adversarial verification and reuse across pods.

## Quick Start

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

Or import directly as a library:

```python
import poset_harness as ph

graphs = ph.build_core_graphs()
ok, meta = ph.verify_cohomomorphism(graphs["P6"], graphs["C7"], [0, 0, 2, 2, 4, 4])
res = ph.find_cohomomorphism(graphs["C9"], graphs["Pet"], target_vertex_transitive=True)
sdp = ph.solve_lovasz_vartheta(graphs["C7"], solver="CLARABEL")
```

## Convention

Following Vrana (2019, Prop. 3.12) and `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §4 & §7, a **co-homomorphism** `G <= H` is a graph homomorphism `f : complement(G) -> complement(H)`:

$$\forall u \neq v \in V(G):\quad A_G[u,v] = 0 \implies f(u) \neq f(v) \text{ and } A_H[f(u), f(v)] = 0.$$

The harness explicitly includes a direction guard verifying that the ordinary homomorphism `C7 -> C5` (`[0, 1, 0, 1, 2, 3, 4]`) exists while the co-homomorphism `C7 <= C5` is proved nonexistent (`alpha(C7)=3 > 2=alpha(C5)`).

## Summary of Exact vs Numerical Results (`output.json`, runtime `0.63 s`)

### Exact arithmetic / exhaustive search (proved)
- **Graph constructors & calibration:** All 11 core + 4 extra adjacency matrices validated (symmetric, 0–1, zero diagonal). `Pet` verified as `SRG(10,3,0,1)`, `G27` verified as `SRG(27,10,1,5)` and cross-checked bit-for-bit against `scripts/calibration_suite.py` (`C5`, `C7`, `Cbar7`, `G27`).
- **Haemers witness on `G27`:** Exact Bareiss elimination over `Q` gives `rank_Q(I - A_G27) = 7`.
- **Discrete invariants (`alpha`, `omega`, `chi_bar`, odd girths):** Verified by explicit maximum independent sets, maximum cliques, and clique-cover partitions for all 15 graphs.
- **Strong-product anchors:** `alpha(C5^2) = 5`, `alpha(C7^2) = 10`, `alpha(C7 x Cbar7) = 7`.
- **Complete `11 x 11` co-homomorphism poset:** All 121 ordered pairs decided with **0 inconclusive**:
  - `66` `verified_exists` (all mappings re-checked independently),
  - `55` `proved_nonexistent` (`53` by exact `alpha` / `chi_bar` / complement odd-girth / target-is-clique obstructions; `2` by exhaustive backtracking: `C9 <= Pet` exhausted in `67` nodes, `Pet <= C9` in `275` nodes — independently re-verified with zero-shared-code DFS in `265` and `703` nodes).
- **Transitivity:** `288/288` verified triples checked by explicit witness composition (`0` failures).
- **Minimal 7-graph Hasse diagram `{K2, P6, C5, C7, Cbar7, C9, Pet}`:**
  `K2 < Cbar7 < C5 < P6 < C7 < {C9, Pet}` (`C9` and `Pet` incomparable).
- **Core 11-graph Hasse diagram:**
  `K2 < Kbar_2 < Cbar7 < C5 < (Kbar_3 ≡ P6) < C7 < Kbar_4 < {C9, Pet} < G27`.
- **Gate-v7 extras:** `P3 <= Kbar_2` (`[0,0,1]`), `C4 <= Kbar_2` (`[0,0,1,1]`), `Cbar9 <= Cbar7`, `Cbar9 <= C5`, `Cbar9 <= C9` all verified.

### Numerical (CLARABEL SDP, primal + dual)
All 15 graphs solved in both primal and dual Lovász `vartheta` formulations with `max_abs_err_vs_analytical = 9.24e-8` and `max_primal_dual_gap = 6.57e-8`:

| Graph | `n` | `m` | `alpha` | `omega` | `chi_bar` | `vartheta` (CLARABEL P) | `vartheta` (exact) | PD gap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `K2` | 2 | 1 | 1 | 2 | 1 | 1.000000000000 | 1 | `5.66e-10` |
| `Kbar_2` | 2 | 0 | 2 | 1 | 2 | 1.999999998303 | 2 | `4.72e-10` |
| `Kbar_3` | 3 | 0 | 3 | 1 | 3 | 2.999999998253 | 3 | `1.26e-09` |
| `Kbar_4` | 4 | 0 | 4 | 1 | 4 | 3.999999998556 | 4 | `1.39e-09` |
| `P6` | 6 | 5 | 3 | 2 | 3 | 3.000000013373 | 3 | `7.11e-09` |
| `C5` | 5 | 5 | 2 | 2 | 3 | 2.236067979342 | `sqrt(5) = 2.236067977500` | `4.33e-10` |
| `C7` | 7 | 7 | 3 | 2 | 4 | 3.317667210430 | `3.317667207394` | `3.54e-09` |
| `Cbar7` | 7 | 14 | 2 | 3 | 3 | 2.109916267590 | `2.109916264175` | `7.23e-10` |
| `C9` | 9 | 9 | 4 | 2 | 5 | 4.360089567461 | `4.360089581434` | `1.09e-08` |
| `Pet` | 10 | 15 | 4 | 2 | 5 | 4.000000010662 | 4 | `4.10e-09` |
| `G27` | 27 | 135 | 6 | 3 | 9 | 9.000000092366 | 9 | `6.57e-08` |

Complement duality products (numerical):
- `vartheta(C7) * vartheta(Cbar7) = 7.0000000177`
- `vartheta(C9) * vartheta(Cbar9) = 9.0000000314`
- `vartheta(Pet) * vartheta(Petbar) = 10.0000000840`

## What Was Killed / Not Claimed
- This harness does **not** propose a new upper bound on `Theta(C7)` and does not break any of Buckets 1–28.
- It confirms the closed controls: `vartheta` (Bucket 3) satisfies all 78 poset/validity/duality checks numerically; `rank_Q(I - A_G27) = 7 < 9 = vartheta(G27)` reproduces the Haemers positive control.
- `C9 <= Pet` and `Pet <= C9` are both killed (exact non-existence).
