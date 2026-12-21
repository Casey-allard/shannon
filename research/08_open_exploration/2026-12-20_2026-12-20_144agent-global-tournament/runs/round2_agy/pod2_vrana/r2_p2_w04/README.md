# `r2_p2_w04` — $\overline{C_7} \sqcup K_1$ & $\mathrm{Paley}(17)$ Exact CLARABEL LP/SDP Feasibility Map

**Pod:** `pod2_vrana` | **Status:** `computer-assisted (exact arithmetic)` | **Candidate:** `false` | **Gate:** `N/A` (feasibility map & cross-graph pinch certificate, not a new $\Theta(C_7)$ upper bound)

## Key Finding (Displaces Bucket 37's `Petbar` Runner-Up)

Across all 17 graphs $\{K_2, \overline{K}_2, \overline{K}_3, \overline{K}_4, P_3, C_4, P_6, C_5, C_7, \overline{C_7}, C_9, \overline{C_9}, C_{13}, \mathrm{Pet}, \overline{\mathrm{Pet}}, \overline{C_7} \sqcup K_1, \mathrm{Paley}(17)\}$ (`134` verified co-homomorphism edges, `16` exact strong-product independence numbers, `41/41` `CLARABEL` SDP solves optimal with `min_dual_eig = +6.69e-14`, `max_eq_residual = 1.74e-13`, `duality_gap = 9.45e-12`):

- **NEW $\mathrm{Paley}(17)$ cross-graph $\operatorname{TH}(\overline{\mathrm{Paley}(17)})$ pinch on $C_7$:**
  The explicit zero-conflict 8-vertex independent set in $C_7 \boxtimes \mathrm{Paley}(17)$
  $$I_1 = [(0,0), (1,3), (2,8), (2,13), (3,1), (4,4), (5,16), (6,5)]$$
  (active set $S_8 = \{0,1,3,4,5,8,13,16\}$, `12` edges in $\overline{\mathrm{Paley}(17)}$, extendable to size $10 = \alpha(C_7 \boxtimes \mathrm{Paley}(17))$ with the same pinch) achieves:
  $$\vartheta(\overline{\mathrm{Paley}(17)}, n_{I_1}) = \mathbf{3.301694342418}$$
  - `dual_t = 3.301694342417`, `duality_gap = 1.13e-12`, `min_dual_eig = +1.02e-12`, `max_eq_residual = 5.39e-15`.
  - **First cross-graph $H \ne \overline{C_7}$ to pinch $C_7$ strictly above the Lean 4 certified lower bound $\Theta_{\mathrm{LB}}(C_7) = 3.258840066218353$** (`+0.0428542762`).
  - **Displaces Bucket 37's runner-up $\overline{\mathrm{Pet}}$ (`1 + sqrt(5) = 3.236067977509`) by `+0.0656263649`.**
  - Only `-0.0159728650` below $\vartheta(C_7) = 3.3176672073940954$ (`3.68×` narrower window `[3.3016943425, 3.3176672074]` whenever $\operatorname{TH}(\overline{\mathrm{Paley}(17)}) \subseteq C(\mathrm{Paley}(17))$).
  - **Global-corridor caveat:** Does **not** move the certified $\Theta(C_7)$ corridor `[3.258840066218353, 3.3176672073940954]`, because a spectral point with $\phi(C_7) < 3.301694$ is allowed to have $C(\mathrm{Paley}(17)) \not\supseteq \operatorname{TH}(\overline{\mathrm{Paley}(17)})$. Likewise, `3.301694342418` is certified as a lower bound on $\max_{I \in \mathcal{I}(C_7 \boxtimes \mathrm{Paley}(17))} \vartheta(\overline{\mathrm{Paley}(17)}, n_I)$ (global optimality over all 119-vertex independent sets is not claimed).

## Exact Cross-Graph $\operatorname{TH}(\overline{H})$ Pinches on $C_7$

| Cross-graph $H$ | $|I|$ | $\vartheta(\overline{H}, n_I)$ | vs $\Theta_{\mathrm{LB}}(C_7)$ | vs $\vartheta(C_7)$ | `min_dual_eig` | `eq_res` | `gap` |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\overline{C_7}$ (`Δ`) | 7 | `3.317667207394` | `+0.05882714` | `+0.00000000` | `+5.9e-13` | `1.7e-18` | `1.6e-13` |
| $\overline{C_7} \sqcup K_1$ (`t=1` on $\overline{C_7}$) | 7 | `3.317667207394` | `+0.05882714` | `+0.00000000` | `+5.9e-13` | `1.7e-18` | `1.6e-13` |
| **$\mathrm{Paley}(17)$ (`I_1`, size 8)** | **8** | **`3.301694342418`** | **`+0.04285428`** | **`-0.01597286`** | `+1.0e-12` | `5.4e-15` | `1.1e-12` |
| $\mathrm{Paley}(17)$ (size-10 ext) | 10 | `3.301694342452` | `+0.04285428` | `-0.01597286` | `+1.2e-11` | `1.7e-13` | `4.9e-12` |
| $\mathrm{Paley}(17)$ (base $C_7$+chord) | 7 | `3.236067977501` | `-0.02277209` | `-0.08159923` | `+7.6e-13` | `2.2e-16` | `2.2e-12` |
| $\overline{\mathrm{Pet}}$ (`[0,7,0,8,2,4,9]`) | 7 | `3.236067977509` | `-0.02277209` | `-0.08159923` | `+3.5e-12` | `6.3e-15` | `3.0e-12` |
| $C_5$ (`[0,2,4,2,4,1,3]`) | 7 | `3.196557593744` | `-0.06228247` | `-0.12110961` | `+1.1e-13` | `7.3e-18` | `1.6e-13` |

## $\mathrm{Paley}(17)$ Scaling Boundary for $s \cdot \operatorname{TH}(\overline{\mathrm{Paley}(17)}) \subseteq C(\mathrm{Paley}(17))$

| $\phi(C_7)$ | $c_{C_7}=1/\phi(C_7)$ | $c_{C_7}\vartheta(C_7)$ | $c_{C_7}\cdot 3.301694$ | $\operatorname{TH}(\overline{\mathrm{Paley}(17)})$ feasible? | Max scale $s$ | Min shrink |
|---:|---:|---:|---:|:---:|---:|---:|
| `3.31766721` ($\vartheta$) | `0.30141661` | `1.000000` | `0.995186` | yes | `1.004838` | `0.000%` |
| `3.30000000` | `0.30303030` | `1.005354` | `1.000513` | **no** | `0.999487` | **`0.051%`** |
| `3.29000000` | `0.30395137` | `1.008409` | `1.003555` | **no** | `0.996458` | **`0.354%`** |
| `3.25884007` ($\Theta_{\mathrm{LB}}$) | `0.30685765` | `1.018052` | `1.013150` | **no** | `0.987021` | **`1.298%`** |

*(Also reproduces New Exclusion 1's `c * vartheta(C_7) = 1.018052 > 1` at `c = 1/Theta_LB(C_7)`.)*

## Exact Disjoint-Union & Co-Homomorphism Structure on $\overline{C_7} \sqcup K_1$

- Exact anti-blocking corner: $C(\overline{C_7} \sqcup K_1) = \{(t b, 1-t) : t \in [0,1],\, b \in C(\overline{C_7})\}^\downarrow$.
- Uniform-type Vrana P3: $x_{\overline{C_7} \sqcup K_1} = \frac{7}{8} x_{\overline{C_7}} + h_2(7/8)$ (at $\vartheta$: `2.80131063`, strictly below $\alpha = 3$ because $\overline{C_7} \sqcup K_1$ is non-VT).
- Worst-case / uniform-corner type: $f_{\max}(\overline{C_7} \sqcup K_1) = 1 + \phi(\overline{C_7})$ (at $\vartheta$: `3.10991626`; under $\phi(C_5) = \sqrt{5}$: `[3.10991626, 3.23606798]`, capped by $1+\sqrt{5}$).
- Minimum hub fiber for $G \le \overline{C_7} \sqcup K_1$ (i.e. $\mathrm{Hom}(\overline{G}, W_7)$): `Cbar_7` (`0/7`), `Cbar_9` (`0/9`) land in $\overline{C_7}$; `C_5` (`1/5`), `Petbar` (`3/10`), `Kbar_3` (`1/3`), `P_6` (`2/6`) factor through $K_3 \subset W_7$.
- For every VT $H$ with $\overline{C_7} \sqcup K_1 \le H$ (`Kbar_4, C_9, C_13, Pet, Paley_17`), $\min \phi(H) \ge 4 \ge 1 + \max \phi(\overline{C_7})$, so $1+\phi(\overline{C_7}) \le \phi(H)$ is strictly implied by linear bounds.

## Verified Product Independence Numbers $\alpha(G \boxtimes H)$ (`MILP status = 0`)

- `C_5 x C_5 = 5`, `C_5 x C_7 = 7`, `C_5 x Cbar_7 = 4`, `C_5 x Petbar = 5`, `C_5 x (Cbar_7 sqcup K_1) = 6`, `C_5 x Paley(17) = 7`
- `C_7 x C_7 = 10`, `C_7 x Cbar_7 = 7`, `C_7 x Petbar = 7`, `C_7 x (Cbar_7 sqcup K_1) = 10`, `C_7 x Paley(17) = 10`
- `Cbar_7 x Paley(17) = 6`, `Cbar_9 x Paley(17) = 6`, `Petbar x Paley(17) = 7`, `C_9 x Cbar_9 = 9`, `Pet x Petbar = 10`

## Exact `CLARABEL` LP Feasibility Intervals (Key Regimes)

| Regime | Feasible? | `C_5` | `C_7` | `Cbar_7` | `Petbar` | `Cbar_7 sqcup K_1` (unif) | `f_max` | `Paley(17)` |
|---|:---:|---|---|---|---|---|---|---|
| `A_bare_gate_v8` | yes | `[2.2361, 3]` | `[3.2588, 4]` | `[2, 3]` | `[2, 3]` | `[3, 4]` | `[3, 4]` | `[4.1231, 6]` |
| `B_full_poset_du_additivity` | yes | `[2.2361, 3]` | `[3.2588, 4]` | `[2, 3]` | `[2.2361, 3]` | `[2.6732, 3.8116]` | `[3, 4]` | `[4.1231, 6]` |
| `C_C7_le_vartheta` | yes | `[2.2361, 3]` | `[3.2588, 3.3177]` | `[2.1099, 3]` | `[2.2361, 3]` | `[2.8013, 3.8116]` | `[3.1099, 4]` | `[4.1231, 6]` |
| `C_C7_le_3.30` | yes | `[2.2361, 3]` | `[3.2588, 3.3000]` | `[2.1212, 3]` | `[2.2361, 3]` | `[2.8144, 3.8116]` | `[3.1212, 4]` | `[4.1231, 6]` |
| `C_C7_le_ThetaLB` | yes | `[2.2361, 3]` | `[3.2588, 3.2588]` | `[2.1480, 3]` | `[2.2361, 3]` | `[2.8455, 3.8116]` | `[3.1480, 4]` | `[4.1231, 6]` |
| `D_with_Paley17_TH_pinch` + `C7 <= vartheta` | yes | `[2.2361, 3]` | **`[3.3017, 3.3177]`** | `[2.1099, 3]` | `[2.2361, 3]` | `[2.8013, 3.8116]` | `[3.1099, 4]` | `[4.1231, 6]` |
| `D_with_Paley17_TH_pinch` + `C5 = sqrt(5)` | yes | `[2.2361, 2.2361]` | **`[3.3017, 3.3177]`** | `[2.1099, 2.2361]` | `[2.2361, 3]` | `[2.8013, 2.9473]` | `[3.1099, 3.2361]` | `[4.1231, 6]` |
| `D_infeas_Paley17_pinch_vs_C7_3.30` | **no** | — | — | — | — | — | — | — |

*(Fixed exact anchors in Regimes B–D: `K_2=1, P_3=2, C_4=2, P_6=3`; `C_9 in [sqrt(18), 5]`, `Cbar_9 in [2, 3]`, `C_13 in [sqrt(39), 7]`, `Pet in [4, 5]`. Lovász $\vartheta$ is asserted strictly inside Regimes B and C.)*

## What Is Exact / Numerical / Killed

- **Exact / Computer-Assisted:** All 17 graph invariants ($\alpha, \omega, \chi(\overline{G}), \bar\chi_f$), `134` verified co-homomorphism maps, `16` verified product $\alpha(G \boxtimes H)$ MILP optima, `41/41` `CLARABEL` SDP solves with full dual receipts (`min_dual_eig >= +6.69e-14`), exact `C_7 x Paley(17)` witness `I_1` (`0` conflicts) certifying $\vartheta(\overline{\mathrm{Paley}(17)}, n_{I_1}) = 3.301694342418$.
- **Killed:** Bucket 37's claim that `Petbar` (`1+sqrt(5)=3.236068`) is the tightest cross-graph pinch below $\overline{C_7}$ is superseded by `Paley(17)` (`3.301694342418`); the naive uniform-type inequality $\phi_{\mathrm{unif}}(\overline{C_7} \sqcup K_1) \ge \alpha = 3$ is invalid on non-VT graphs ($\vartheta$ gives `2.801311 < 3`).
- **Not claimed:** Global maximum of $\vartheta(\overline{\mathrm{Paley}(17)}, n_I)$ over all 119-vertex independent sets, or any movement of the certified $\Theta(C_7)$ corridor.

## Files

- `script.py` — self-contained Python 3.15 script (`CLARABEL` + `scipy.optimize.milp`, zero warnings under `-W error`)
- `output.json` — full invariants, `134` co-homomorphisms, witnesses, `CLARABEL` dual receipts, and all regime intervals
- `submission.json` — structured Round-2 submission record
- `README.md` — concise summary report
