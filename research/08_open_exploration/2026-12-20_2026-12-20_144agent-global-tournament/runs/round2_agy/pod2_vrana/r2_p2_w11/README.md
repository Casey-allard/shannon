# `r2_p2_w11` — Asymmetric Cross-Product Pinch on $C_9 \boxtimes \overline{C}_9$ & $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$

**Pod:** `pod2_vrana`  
**Status:** `numerical` (diagnostic structural analysis; exact MILP/backtracking enumerations + closed-form `1+sqrt(5)` dual matrix + dual-solver `CLARABEL`/`SCS` SDPs; `is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** `3` (Hilbert/PSD/$\vartheta$), `10` (non-self-dual cones), `16` (fractional Haemers), `37` (cross-graph pinch ceiling / `Petbar` $1+\sqrt{5}$).  
**Files:** [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w11/script.py), [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w11/output.json), [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w11/submission.json)

## Run Command & Solver Receipt

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w11/script.py
```

Completes in `34.27s` with zero warnings across `158` dual-verified SDP solves:
- `solver = "CLARABEL"`, `status = "optimal"`
- `min_dual_eig = +1.08e-13` (all strictly positive)
- `max_eq_residual = 4.56e-11`
- `duality_gap = 2.13e-10`
- `max |CLARABEL - SCS| = 7.35e-08`

---

## 1. Exact Maximal Realizable Orbit Pinches (All 4 Complement-Dual Sides)

For $r_0 \mathbf{1}_{|G|} \in C(G)$ and $b \in C(H) = \operatorname{TH}(\overline{H})$, Kronecker closure requires $\langle b, m_I \rangle \le 1/r_0$ for all $I \in \mathcal{I}(G \boxtimes H)$, forcing $1/r_0 \ge \max_I \vartheta(G, m_I)$.

| Directed side $G \boxtimes H \to m_I$ on $H$ | $\alpha(G \boxtimes H)$ | Max-cap orbits | Unrealized cap | Max realizable orbits | Uniform $\Delta$ $\vartheta(G)$ | Max non-diagonal $\vartheta(G, m_I)$ | Non-diag ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_9 \boxtimes \overline{C}_9 \to \overline{C}_9$ | 9 | 35 | 0 | **35** | `4.360089581` | **`4.000000001`** (all 34) | `0.917412` |
| $\overline{C}_9 \boxtimes C_9 \to C_9$ | 9 | 7 | 0 | **7** | `2.064177772` | **`2.000000001`** (all 6) | `0.968909` |
| $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}} \to \overline{\mathrm{Pet}}$ | 10 | 18 | **10** | **40** | `4.000000000` | **`4.000000001`** (all 39) | `1.000000` |
| $\overline{\mathrm{Pet}} \boxtimes \mathrm{Pet} \to \mathrm{Pet}$ | 10 | 5 | 0 | **5** | `2.500000000` | **`2.000000001`** (all 4) | `0.800000` |

**Total:** `87` maximal realizable orbits across all four directed sides (`4` uniform diagonals + `83` non-diagonal orbits). Every single one of the `83` non-diagonal maximal realizable orbits collapses identically to $\alpha(G, m_I) = \vartheta(G, m_I) = \mathrm{QSTAB}(G, m_I)$ (`4` on $C_9, \mathrm{Pet}$; `2` on $\overline{C}_9, \overline{\mathrm{Pet}}$), with `sum = 8` for all 34 ($C_9 \boxtimes \overline{C}_9$) and 39 ($\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$) orbits, and `sum <= 8` on the other two sides.

### The 10 Unrealized Clique-Capped Pseudo-Pinches on $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$

All `10` unrealized maximal clique-capped orbits have `sum >= 9` ($m \ne \mathbf{1}_{10}$), are **all feasible** under the complete maximal-clique LP relaxation of $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$, yet are **all killed** by $\operatorname{TH}(\overline{\mathrm{Pet}}) \otimes \operatorname{TH}(\mathrm{Pet}) \subseteq \operatorname{STAB}(\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}})^\circ$:

| `sum` | $m$ on $\overline{\mathrm{Pet}}$ | $\vartheta(\mathrm{Pet}, m)$ | Excess vs $\vartheta(\mathrm{Pet})=4$ | `QSTAB` | Clique-LP feasible |
|---:|---|---:|---:|---:|---|
| 10 | `[0,0,2,2,2,0,2,2,0,0]` | `4.472135955` ($2\sqrt{5}$) | `+0.472135955` | `5.0` | `true` |
| 10 | `[0,0,2,2,2,1,1,1,1,0]` | `4.472135955` ($2\sqrt{5}$) | `+0.472135955` | `5.0` | `true` |
| 10 | `[0,1,1,2,1,2,1,1,1,0]` | `4.338044459` | `+0.338044459` | `5.0` | `true` |
| 9 | `[0,0,1,1,3,0,1,1,0,2]` | `4.236067978` ($2+\sqrt{5}$) | `+0.236067978` | `4.5` | `true` |
| 9 | `[0,0,1,2,3,0,1,1,0,1]` | `4.196557594` | `+0.196557594` | `4.5` | `true` |
| 9 | `[0,0,1,1,2,0,2,2,0,1]` | `4.196557594` | `+0.196557594` | `4.5` | `true` |
| 9 | `[0,0,1,1,2,1,1,1,1,1]` | `4.196557594` | `+0.196557594` | `4.5` | `true` |
| 9 | `[0,0,1,1,1,1,2,2,1,0]` | `4.187158691` | `+0.187158691` | `4.5` | `true` |
| 9 | `[0,0,1,1,1,0,3,3,0,0]` | `4.187158691` | `+0.187158691` | `4.5` | `true` |
| 9 | `[0,0,1,2,1,0,2,3,0,0]` | `4.131652498` | `+0.131652498` | `4.5` | `true` |

All `41` `sum = 8` clique-capped orbits on $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$ are realizable (`0` unrealized; `39` maximal + `2` dominated by $\mathbf{1}_{10}$).

---

## 2. What Is Proved vs Exact / Computer-Assisted vs Numerical vs Killed

### Proved (written proof)
1. **Why all 34 ($C_9$) and 39 ($\mathrm{Pet}$) non-diagonal maximal orbits collapse to `4`:** Both $C_9$ and $\mathrm{Pet}$ are triangle-free with the property that deleting any closed neighborhood $N[S]$ ($|S| \ge 1$) leaves a bipartite graph (for $\mathrm{Pet}$, girth 5 implies $\mathrm{Pet} - N[v] \cong C_6$ and $|\mathrm{Pet} - N[S]| \le 3$ for $|S| \ge 2$). By Nemhauser–Trotter half-integrality, every extreme point of $\mathrm{QSTAB}(G)$ is either $\mathbf{1}_S$ ($S \in \mathcal{I}(G)$) or in $\{0, 1/2\}^{|V|}$. Since every $m_I \in P_{\mathrm{cap}}(G, \overline{G})$ has $m_I(S) \le \alpha(G) = 4$, any non-diagonal orbit with $\sum m_I \le 8$ satisfies $\mathrm{QSTAB}(G, m_I) \le \max(4, \frac{1}{2}\sum m_I) = 4$.
2. **No new constraint beats $\overline{\mathrm{Pet}}$'s $1 + \sqrt{5} = 3.236067977499790$ on $C_7$:**
   - The unique max-size IS orbit of $C_9 \boxtimes \overline{C}_9$ and $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$ only enforces the Gate v8 complement-dual products $\phi(C_9)\phi(\overline{C}_9) \ge 9$ and $\phi(\mathrm{Pet})\phi(\overline{\mathrm{Pet}}) \ge 10$, which stay completely slack against $\phi(C_7) \le \vartheta(C_7) = 3.317667$ (even $\phi(\overline{\mathrm{Pet}}) \ge \sqrt{5}$ only forces $\phi(\mathrm{Pet}) \ge 2\sqrt{5} = 4.472136$).
   - **Exact closed-form dual certificate for $\overline{\mathrm{Pet}}$'s $1+\sqrt{5}$:** On the 6-vertex induced subgraph `[4, 2, 6, 7, 3, 9]` ($C_5$ + pendant) with weights `[2, 1, 1, 1, 1, 1]`, the closed-form symmetric matrix $B$ reproduces $\lambda_{\max}(B) = 1+\sqrt{5} = 3.2360679774997902$ (`abs_diff = 4.44e-16`), sitting `-0.022772` below $\Theta_{\mathrm{LB}}(C_7) = 3.258840$.

### Exact / Computer-Assisted (MILP & exhaustive backtracking)
1. **Complete `iff` realizability characterization:**
   - On $C_9 \boxtimes \overline{C}_9$, $\overline{C}_9 \boxtimes C_9$, and $\overline{\mathrm{Pet}} \boxtimes \mathrm{Pet}$: **every** $m \in P_{\mathrm{cap}}(G, H)$ is realizable (`unrealized_cap = 0`).
   - On $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$: `41/41` `sum = 8` cap orbits are realizable, `10/10` non-uniform `sum >= 9` cap orbits are unrealizable, and all `10` satisfy $\vartheta(\mathrm{Pet}, m) > 4$. Hence $m \in P_{\mathrm{cap}}(\mathrm{Pet}, \overline{\mathrm{Pet}})$ is realizable $\iff \vartheta(\mathrm{Pet}, m) \le 4$.
2. **Exact `Aut`-bijection theorem for max-size independent sets:** Backtracking proves `0` non-bijective endomorphisms of $\overline{C}_9$ and $\overline{\mathrm{Pet}}$. Thus **all `18` size-9 IS** of $C_9 \boxtimes \overline{C}_9$ are graphs of $D_9$ automorphisms, and **all `120` size-10 IS** of $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$ are graphs of $S_5$ automorphisms.
3. **Exact co-homomorphism transfer onto $C_7$:**
   - There are **`0` homomorphisms $C_7 \to C_9$** (no pullback of $\Delta_{C_9}$ into $C_7 \boxtimes \overline{C}_9$).
   - Mod $S_5$ (with $g(0)=0$), there are **`14` homomorphisms $g: C_7 \to \mathrm{Pet}$** ($\overline{C}_7 \le \overline{\mathrm{Pet}}$) yielding exactly **2** fiber orbits on $\mathrm{Pet}$:
     - `gm1 = [0,0,1,1,1,0,2,2,0,0]` (`hom_g = [0,7,0,7,3,4,9]`) $\to \vartheta(\mathrm{Pet}, gm_1) = 3.196557594$ (exact $C_5$ pinch).
     - `gm2 = [0,0,1,1,2,0,1,1,0,1]` (`hom_g = [0,7,0,8,2,4,9]`) $\to \vartheta(\mathrm{Pet}, gm_2) = 1+\sqrt{5} = 3.236067978$ (exact $\overline{\mathrm{Pet}}$ runner-up pinch, proving it IS the pullback of $\Delta_{\mathrm{Pet}}$!).
4. **Distance-orbit structural contrast ($D_9$ vs $S_5$):**
   - $C_9 \boxtimes \overline{C}_9$ ($D_9$, 5 orbits): all 5 orbits satisfy $\alpha(O_k) = \vartheta(O_k) = 9$ (zero gap, identical to $C_7 \boxtimes \overline{C}_7$).
   - $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$ ($S_5$, 3 orbits): `O_0` (size 10) has $\alpha = \vartheta = 10$, but non-diagonal orbits have strict gaps — **`O_1` (size 30): $\alpha = 7 < 7.5 = \vartheta$** (gap `+0.500`), **`O_2` (size 60): $\alpha = 9 < 9.993992 = \vartheta$** (gap `+0.994`). Explicit `sum = 8` non-automorphism witnesses `(1,7,0)` and `(0,7,1)` are saved in `output.json`.

### Numerical (dual-solver `CLARABEL` + `SCS`)
- All `158` weighted/orbit $\vartheta$ SDP solves agree between `CLARABEL` and `SCS` to `<= 7.35e-8`, with `min_dual_eig >= +1.08e-13`, `max_eq_residual <= 4.56e-11`, and `duality_gap <= 2.13e-10`.
- **Supplementary cross-pairs:**
  - $\mathrm{Pet} \boxtimes \overline{C}_9 \to \overline{C}_9$ (`35` max-cap orbits): top cap (`sum=9`, $\mathbf{1}_9$, $\vartheta = 4.360090$) is unrealizable (LP-feasible); top realizable cap orbit (`sum=8`) hits $\vartheta(C_9, m) = 4.000000$ (`ratio = 1.000000`).
  - $C_9 \boxtimes \overline{\mathrm{Pet}} \to \overline{\mathrm{Pet}}$ (`18` max-cap orbits): top cap (`sum=10`, $2\sqrt{5} = 4.472136$) is unrealizable (LP-feasible); top realizable cap orbit (`sum=9`, `[0,0,1,1,3,0,1,1,0,2]`) hits **$2+\sqrt{5} = 4.236067978$** (`ratio = 0.971555`, literally `1 + (1 + sqrt(5))`).

### Killed / Obstructed
- **Obtaining a tighter $C_7$ pinch than $\overline{\mathrm{Pet}}$'s $1 + \sqrt{5} = 3.236068$ from $C_9 \boxtimes \overline{C}_9$ or $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$:** **Killed.** All 83 non-diagonal maximal realizable orbits collapse identically to $\alpha = \vartheta = \mathrm{QSTAB}$; $\Delta_{C_9}$ does not pull back to $C_7$ (`0` homs $C_7 \to C_9$); and $\Delta_{\mathrm{Pet}}$'s pullback reproduces `1 + sqrt(5)` exactly as its maximum.
- **Finding a non-diagonal frustum-breaking cut for $P_{\overline{C}_9}(r_0)$ or $P_{\overline{\mathrm{Pet}}}(r_0)$:** **Killed.** Because every non-diagonal orbit satisfies $\mathrm{QSTAB}(G, m_I) = \alpha(G) = 4$, the truncated frustum $P_{\overline{G}}(r_0) = \mathrm{QSTAB}(G) \cap \{\sum b \le 1/r_0\}$ survives all 35 ($C_9$) and 40 ($\mathrm{Pet}$) maximal realizable orbits for all $r_0 \le 1/4$ (and analogously for $\overline{C}_9, \overline{\mathrm{Pet}}$ for all $s_0 \le 1/2$).
