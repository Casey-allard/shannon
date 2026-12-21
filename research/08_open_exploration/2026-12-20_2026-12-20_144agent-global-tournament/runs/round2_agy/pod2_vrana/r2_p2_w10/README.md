# `r2_p2_w10` — Paley(17), $C_{13}$, $\overline{C_{13}}$, and $\overline{C_7} \sqcup K_1$ Vrana Poset-Pinch Extension

**Pod:** `pod2_vrana` | **Status:** `numerical` (`is_candidate: false`, `gate_passed: false`)  
**Files:** [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w10/script.py), [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w10/output.json), [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w10/submission.json)

## 1. Key Finding: `Paley(17)` Breaks Past $\Theta_{\text{LB}}(C_7)$ Without Containing $C_7$ or $\overline{C_7}$

Bucket 37 / `p2_w18` recorded $\overline{\text{Pet}}$ at $1+\sqrt{5}=3.236068$ as the tightest non-$\overline{C_7}$ cross-graph pinch on $K(r_0)$. Adding `Paley(17)` **overturns that ceiling**:

| Cross-graph $H$ | $\alpha(C_7 \boxtimes H)$ | Has induced $\overline{C_7}$? | $\max_I \vartheta(\overline{H}, m_I)$ | Gap vs $\Theta_{\text{LB}}=3.258840$ | Gap vs $\vartheta(C_7)=3.317667$ |
|---|---:|---|---:|---:|---:|
| **`Cbar7_u_K1`** | 10 | Yes (`Cbar7` summand) | **`3.3176672074`** | `+0.058827` | `0.000000` |
| **`Paley17` (NEW)** | 10 | **No (proved)** | **`3.3016943425`** | **`+0.042854`** | **`-0.015973`** |
| `CbarPet` (`p2_w18`) | 7 | No | `3.2360679775` ($1+\sqrt{5}$) | `-0.022772` | `-0.081599` |
| **`C13`** | 19 | No | `3.0204700122` (sampled, 250 trials) | `-0.238370` | `-0.297197` |
| **`Cbar13`** | 6 | No | **`3.0000000000`** (proved exact) | `-0.258840` | `-0.317667` |

- **Verified size-10 witness in $C_7 \boxtimes \text{Paley}(17)$:** `[(0,5),(1,0),(1,11),(2,6),(3,1),(3,13),(4,7),(5,4),(5,10),(6,15)]` — uniform weight 1 on the 10-vertex induced subgraph $H_{10} = \overline{\text{Paley}(17)}[\{0,1,4,5,6,7,10,11,13,15\}]$ (24 edges, $\alpha=\omega=3$, $H_{10} \le C_7$ via fiber sizes `[1,2,1,2,1,2,1]`, $C_7 \not\le H_{10}$).
- **Independent zero-shared-code dual-solver check:** `CLARABEL` primal `3.301694342450544`, `CLARABEL` dual `3.301694342416889` (`gap = 3.365e-11`, `min_eig(Y-W) = -1.123e-11`, `min_eig(X) = -3.204e-12`), `SCS` primal `3.301694342384221`. (A second distinct orbit `{0,1,3,4,5,10,11,12,14,15}` also hit `3.301694342759`.)
- **Consequence:** Any Vrana dual corner with $K(r_0) \subseteq C(C_7)$ and $C(\text{Paley}(17)) \supseteq \operatorname{TH}(\overline{\text{Paley}(17)})$ is forced to $r_0 \le 1/3.301694342451 = 0.302875$, eliminating **72.85%** of the open corridor `[3.258840, 3.317667)`.
- **`Cbar7_u_K1`:** reproduces the exact `POD1C` exclusion ratio `vartheta(C_7) / 3.258840066218353 = 1.018051558 > 1`.

## 2. Extended Poset (`EXTENDED_15`: 101 Co-homomorphism Edges, 46 New)

New invariants: `Paley17` ($n=17, \alpha=\omega=3, \bar\chi_f=17/3, \vartheta=\sqrt{17}=4.123106$), `C13` ($n=13, \alpha=6, \omega=2, \bar\chi_f=6.5, \vartheta=6.404169$), `Cbar13` ($n=13, \alpha=2, \omega=6, \bar\chi_f=13/6, \vartheta=2.029928$), `Cbar7_u_K1` ($n=8, \alpha=\omega=3, \bar\chi_f=10/3, \vartheta=3.109916$).

New Hasse links (all 101 witnesses verified by `verify_cohom`):
`Kbar2=P6bar < Cbar13 < C9bar < Cbar7 < C5 < Petbar < P6 < Cbar7_u_K1 < {C9, Pet, Paley17}`, `P6 < C7 < {C9, Pet}`, `{C9, Pet, Paley17} < C13`.
Key proved non-edges: `C7 <= Paley17` (exhaustive search), `Cbar7_u_K1 <= C7` (1-line proof: apex maps to $v \in \overline{C_7}$, forcing $C_7 \to N_{\overline{C_7}}(v) \cong P_4$, impossible since $C_7$ is odd).

## 3. Poset LP Intervals on $\phi(C_7)$ and $\phi(\overline{C_7})$ (`CLARABEL` + `HiGHS`)

62/62 certified `CLARABEL` solves: `min_dual_eig = 7.00e-17`, `max_eq_residual = 1.59e-12`, `duality_gap = 1.17e-9`, `max |CLARABEL - HiGHS| = 2.14e-13`.

| Regime | $\phi(C_7)$ interval | $\phi(\overline{C_7})$ interval |
|---|---|---|
| `core7_with_chibarf_ceiling` (`p2_w17`) | `[3.162278, 3.500000]` | `[2.000000, 2.333333]` |
| `extended11_with_chibarf_ceiling` (`p2_w17`) | `[3.162278, 3.500000]` | `[2.000000, 2.333333]` |
| `extended15_bare_no_ceiling` | `[3.162278, ∞)` | `[2.000000, ∞)` |
| `extended15_with_chibarf_ceiling` | `[3.162278, 3.500000]` | `[2.000000, 2.333333]` |
| `extended15_with_additivity_chibarf_ceiling` | `[3.162278, 3.500000]` | `[2.000000, 2.333333]` |
| **`extended15_others_pinned_to_vartheta`** | **`[3.215521, 3.500000]`** | `[2.064178, 2.236068]` |
| `extended15_pinned_except_cbar7_family_with_additivity` | `[3.162278, 3.500000]` | `[2.064178, 2.236068]` |
| `extended15_with_higher_powers_c7_3_and_5` | `[3.257866, 3.500000]` | `[2.000000, 2.333333]` |
| `extended15_with_cert_theta_lb_325884` | `[3.258840, 3.500000]` | `[2.000000, 2.333333]` |
| `extended17_with_chibarf_ceiling` | `[3.162278, 3.500000]` | `[2.000000, 2.333333]` |

## 4. Proved / Exact / Numerical / Killed Summary

- **Proved:** All 101 co-homomorphism witnesses; `Cbar7_u_K1 </<= C7`; `Paley(17)` has no induced $C_7$ or $\overline{C_7}$ (via $x \mapsto 3x \bmod 17$); $\max_I \vartheta(C_{13}, m_I) = 3$ on $C_7 \boxtimes \overline{C_{13}}$ (proper support $\implies$ linear forest $\implies$ perfect $\implies \alpha_w \le \alpha(C_7) = 3$).
- **Exact (verified witnesses):** `C13^2 = 39` (`{(x, 2x+c mod 13): c in {0,4,8}}`), `Paley17^2 = 17` (`{(x, 3x mod 17)}`), `C13 x Cbar13 = 13` (diagonal), `Paley17 x C7 = 10`, `Paley17 x C5 = 7`, `Pet x Paley17 = 13`, `C13 x C7 = 19`, `C13 x C9 = 26`, `K_min(c)` passes `1,650/1,650` clique pullbacks on `EXTENDED_15`. (`Paley17 x C13 >= 19` hit 25s time limit; trivial product is 18.)
- **Numerical (dual-solver certified):** All LP intervals (`CLARABEL` vs `HiGHS` diff `<= 2.14e-13`), `Paley(17)` `H_10` pinch `3.301694342451` (`CLARABEL` primal/dual + `SCS`), `Paley(17)` `C_5+pendant` pinch `3.236067977661`, `C_13` sampled max `3.020470`, `116` new non-uniform $\operatorname{TH}$ pullbacks (`beats_cH=True, beats_cG=False`).
- **Killed:** (1) Pair-only bare axioms on `EXTENDED_15` / `EXTENDED_17` (even with exact $\overline{C_7} \sqcup K_1$ additivity) still fail to tighten `phi(C_7)` past $\sqrt{10}$; (2) Bucket 37's claim that no cross-graph $H \ne \overline{C_7}$ reaches $\Theta_{\text{LB}}(C_7)$ is refuted by `Paley(17)`.
