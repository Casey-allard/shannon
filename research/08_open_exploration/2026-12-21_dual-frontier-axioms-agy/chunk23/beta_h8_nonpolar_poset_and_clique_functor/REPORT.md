# Chunk 23 — `Beta-H8-Poset-And-Clique-Functor` Report

- **Date:** 2026-12-23
- **Runtime:** `0.654 s` (single-threaded, `< 35 MB` RAM)
- **`results.json` SHA-256:** `82d77ce499a79e1762a93cba9aaf7329cc07ec2a2b1cb8da321db6318cd490d5`

## 1. Part A — `H_8`-Augmented Bare-Axiom Poset & Pinch Audit

- Co-homomorphisms `H_8 <= C_7`: `14` total, `1` mod `D_7` (`f0 = [0, 3, 1, 4, 6, 2, 2, 5]`, fibers `[1, 1, 2, 1, 1, 1, 1]`)
- Co-homomorphisms `Hbar_8 <= Cbar_7`: `0` total, `0` mod `D_7`

| Product | `n` | Exact `alpha` |
|---|---:|---:|
| `H_8 x C_7` | 56 | 10 |
| `Hbar_8 x C_7` | 56 | 9 |
| `H_8 x Cbar_7` | 56 | 6 |
| `H_8 x Hbar_8` | 64 | 9 |
| `H_8 x C_5` | 40 | 7 |
| `Hbar_8 x C_5` | 40 | 6 |
| `H_8^2` | 64 | 10 |
| `Hbar_8^2` | 64 | 9 |
| `C_7^2` | 49 | 10 |
| `C_7 x Cbar_7` | 49 | 7 |
| `Cbar_7^2` | 49 | 4 |

| `B` | `r_B` | `alpha(H_8 x B)` | Implied `phi(C_7)` LB | Clique pullback max |
|---|---:|---:|---:|---:|
| `Hbar_8` | 0.333333 | 9 | 3.000000 | 1.000000 |
| `Cbar_7` | 0.447214 | 6 | 2.683282 | 0.894427 |
| `C_7` | 0.301417 | 10 | 3.014166 | 0.904250 |
| `C_5` | 0.447214 | 7 | 3.130495 | 0.894427 |
| `H_8` | 0.302875 | 10 | 3.028748 | 0.908624 |

## 2. Part B — Maximal-Clique Kronecker Functor & `W^*` Pullbacks

| Graph | `B` shape | `rank` | `det` | `W^*` min entry | `W^*` frac neg | `phi_{W>=0}` |
|---|---|---:|---:|---:|---:|---:|
| `C_5` | `[5, 5]` | 5 | -2.00 | -0.211803 | 0.4000 | infeas |
| `C_7` | `[7, 7]` | 7 | -2.00 | -0.242149 | 0.5714 | infeas |
| `Cbar_7` | `[7, 7]` | 7 | -3.00 | -0.167454 | 0.5714 | infeas |
| `G_27` | `[27, 45]` | 21 | n/a | 0.000494 | 0.0000 | infeas |

- Kronecker clique checks exact: `True`
- `dual_nonneg_collapse_check` forces diagonal `W` on all 9 base graphs: `True`
- `G_27` incidence rank: `21/27` (`recon_fro_err=0.272166`, kernel = 6D `-5` eigenspace)
- `phi_{W>=0}` Gates: `{'all_gate_graphs_feasible': False, 'gate1_submult': False, 'gate2_C5': False, 'gate3_W32_3': False, 'all_pass': False}`
- Tightest `phi(C_7)` LB from `H_8` pinch: `3.130495` (`> 3.301694`: `False`)
