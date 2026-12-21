# `r2_p2_w02` — Simultaneous Anti-Blocking Corner Map on $C_7 \boxtimes \overline{\mathrm{Pet}}$ ($1+\sqrt{5}$ Pinch) and $C_7 \boxtimes \overline{C_7}$

**Pod:** `pod2_vrana` | **Status:** `proved (written proof)` (structural characterization; **`is_candidate: false`**, **`gate_passed: false`** — does not produce a global all-graph $\otimes$-closed functional beating $\vartheta(C_7)$)  
**Run command:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
**Runtime:** `58.074 s` (Python 3.15, `numpy 2.5.4`, `scipy 1.18.1`, `cvxpy 1.9.4`, `clarabel 0.11.1`, `scs 3.4.0`).

---

## 1. Proved / Exact Results

1. **Exact 2-Line Proof & Rank-3 Umbrella Witness for Bucket 37's $1+\sqrt{5}$ Pinch:**
   - Across all `396,341` state 7-cycles of $C_7 \boxtimes \overline{\mathrm{Pet}}$, there are exactly **9 maximal realizable $\mathrm{Aut}(\mathrm{Pet})$-orbits** of multiplicity vectors $m_I$.
   - The tightest orbit is $m^* = [0,0,0,0,1,1,1,1,1,2]$ (sum 7), whose active induced subgraph in $\mathrm{Pet}$ is the 5-cycle `5-7-9-6-8-5` plus pendant `4` attached to `9` (weight 2 at `9`, 1 elsewhere).
   - **No $\mathrm{TH}(\mathrm{Pet})$ SDP is required to force $1+\sqrt{5}$:** for any $b \in C(\overline{\mathrm{Pet}}) \subseteq \mathrm{STAB}(\overline{\mathrm{Pet}})^\circ$ satisfying the uniform $C_5$ cap $\sum_{v \in C_5} b_v \le \sqrt{5}$ (from $C_5 \le \overline{\mathrm{Pet}}$ and $\phi(C_5)=\sqrt{5}$),
     $$\langle b, m^* \rangle = (b_5 + b_6 + b_7 + b_8 + b_9) + (b_4 + b_9) \le \sqrt{5} + 1 = 1 + \sqrt{5} = 3.236067977499790.$$
   - **Exact attainment witness $b_{\mathrm{Pet}}^* \in \mathrm{TH}(\mathrm{Pet})$:**
     $$b_5 = b_6 = b_7 = b_8 = b_9 = \frac{1}{\sqrt{5}},\qquad b_4 = 1 - \frac{1}{\sqrt{5}},\qquad b_0 = b_1 = b_2 = b_3 = 0.$$
     Verified with explicit 3D unit handles ($u_k$ the standard $C_5$ Lovász umbrella; $u_4 = (c - \cos\theta\, u_9)/\sin\theta$): `abs_diff = 0.0`, `rank3_umbrella_max_norm_err = 2.22e-16`, `rank3_umbrella_max_orth_err = 1.67e-16`, `gram_max_diag_err = 5.55e-17`, `gram_max_edge_err = 7.40e-17`, `gram_min_eig = -1.79e-16`.
   - **Exact pullback factorization:** $m^*$ is the multiplicity vector of the closed 7-walk $h = [5,7,9,4,9,6,8]$ in $\mathrm{Pet}$, i.e., a verified **co-homomorphism $h : \overline{C_7} \le \overline{\mathrm{Pet}}$**. Thus $I^* = (\mathrm{id} \times h)(\Delta)$ is literally the pullback of the $C_7 \boxtimes \overline{C_7}$ diagonal $\Delta$ along $h$.

2. **Exact Bipolar Duality & Simultaneous Corner on $C_7 \boxtimes \overline{\mathrm{Pet}}$ and $C_7 \boxtimes \overline{C_7}$:**
   - For all $r_0 = 1/\phi \in (2/7, 1/3]$, the minimal dual frustum on $\overline{C_7}$ is the **exact anti-blocking polar** of the pyramid cap $K(r_0) = \mathrm{conv}(\{e_i+e_{i+1}\}, r_0\mathbf{1}_7)^\downarrow$:
     $$P_{\overline{C_7}}(r_0) = K(r_0)^\circ = \mathrm{QSTAB}(\overline{C_7}) \cap \Big\{\sum_{i=0}^6 b_i \le \frac{1}{r_0}\Big\},\qquad P_{\overline{C_7}}(r_0)^\circ = K(r_0).$$
   - Verified in exact `fractions.Fraction` arithmetic (`r_0 = 3/10, 7/23, 306857/1000000`): all 7 top vertices $v_{\mathrm{top}} = (\phi-3)\mathbf{1}_7 + (7-2\phi)\mathbf{1}_{I_k}$ satisfy $v_{\mathrm{top}} \ge 0$, $\sum v_{\mathrm{top}} = \phi$, edge sums $\le 1$, $\langle r_0\mathbf{1}_7, v_{\mathrm{top}}\rangle = 1$, averaging the 7 $\Delta_k(v_{\mathrm{top}})\le 1$ facets recovers $\sum b_7 \le 7 r_0$, and $((4-\phi)+(\phi-3))^2 = 1$ holds identically on $\overline{C_7}^{\boxtimes 2}$.
   - **Simultaneous feasibility:** For every $r_0 \in [1/\vartheta(C_7),\; 1/(1+\sqrt{5})]$ (including $r_{\Theta,\mathrm{LB}} = 1/3.258840066218353 = 0.306857649$),
     $$K(r_0) \otimes P_{\overline{C_7}}(r_0) \subseteq \mathrm{STAB}(C_7 \boxtimes \overline{C_7})^\circ \quad\text{AND}\quad K(r_0) \otimes P_{\overline{\mathrm{Pet}}}^{C_5,\mathrm{unif}} \subseteq \mathrm{STAB}(C_7 \boxtimes \overline{\mathrm{Pet}})^\circ,$$
     where $P_{\overline{\mathrm{Pet}}}^{C_5,\mathrm{unif}} := \mathrm{STAB}(\overline{\mathrm{Pet}})^\circ \cap \{\sum_{v \in C_5} b_v \le \sqrt{5}\;\forall\, 12\text{ induced }C_5 \subset \mathrm{Pet}\}$.
   - Furthermore, all product checks on the 14-vertex frustum and $P_{\overline{\mathrm{Pet}}}^{C_5}$ pass **with exact equality `1.0`** at $\phi = \Theta_{\mathrm{LB}}$:
     - $\alpha(\overline{C_7}^{\boxtimes 2}) = 4$, $\max\langle v_{\mathrm{top}}^{\otimes 2}, \mathbf{1}_I\rangle = 1.0$.
     - $\alpha(\overline{C_7} \boxtimes \overline{\mathrm{Pet}}) = 4$, $\max\langle v_{\mathrm{top}} \otimes b_{\mathrm{Pet}}^*, \mathbf{1}_I\rangle = 1.0$, $\max\langle v_{\mathrm{top}} \otimes \frac{1}{\sqrt{5}}\mathbf{1}_{10}, \mathbf{1}_I\rangle = 2/\sqrt{5} = 0.894427191$.
     - $\alpha(\overline{\mathrm{Pet}}^{\boxtimes 2}) = 5$ (witness `[(0,0),(1,2),(2,4),(3,1),(4,3)]`), $\max\langle (b_{\mathrm{Pet}}^*)^{\otimes 2}, \mathbf{1}_I\rangle = 1.0$, $\max\langle b_{\mathrm{Pet}}^* \otimes \frac{1}{\sqrt{5}}\mathbf{1}_{10}, \mathbf{1}_I\rangle = 1.0$.
     - $\alpha(\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}) = 10$ (so $\phi(\overline{\mathrm{Pet}})=\sqrt{5}$ forces $\phi(\mathrm{Pet})\ge 2\sqrt{5}=4.472136 > 4$).

3. **Verified Co-Homomorphism Chain (explicit witnesses in `output.json`):**
   `K_2 <= Cbar9 <= Cbar7 <= C5 <= Petbar <= C7 <= {C9, Pet}`, plus `P3 <= Kbar_2`, `C4 <= Kbar_2`, `P6 <= Kbar_3`, `P6 <= C7`.

---

## 2. Numerical Results (`CLARABEL` + `SCS` Cross-Checks)

### Four Corner Models on $\overline{\mathrm{Pet}}$ across $C_7 \boxtimes \overline{\mathrm{Pet}}$

| Quantity | $\mathrm{STAB}(\overline{\mathrm{Pet}})^\circ$ | $+12\,C_5\text{-unif}$ | $+12\,C_5\text{-TH}$ | $\mathrm{TH}(\mathrm{Pet})$ |
|---|---:|---:|---:|---:|
| $m^* = [0,0,0,0,1,1,1,1,1,2]$ | `3.500000` | **`3.236068`** | **`3.236068`** | **`3.236068`** |
| $m_2 = [0,0,0,0,0,1,1,2,1,2]$ | `3.500000` | `3.236068` | **`3.196558`** | **`3.196558`** |
| All 7 other maximal orbits | `3.000000` | `3.000000` | `3.000000` | `3.000000` |
| $\max\sum_{v=0}^9 b_v$ | `4.999999998` | **`4.472135955`** ($2\sqrt{5}$) | **`4.472135918`** ($2\sqrt{5}$) | `3.999999995` ($4$) |

Separating weight witness $w = [3,1,2,2,1,3,1,2,1,2]$: $+12\,C_5\text{-TH} = 8.29692964$ vs $\mathrm{TH}(\mathrm{Pet}) = 7.99999998$ (gap `+0.29692966`). Thus $P_{\overline{\mathrm{Pet}}}^{C_5} \supsetneq \mathrm{TH}(\mathrm{Pet})$ globally (tightening $\phi(\overline{\mathrm{Pet}})$ from $2.5$ to $\sqrt{5}$ by factor $\sqrt{5}/2 = 1.118034$) while matching $\mathrm{TH}(\mathrm{Pet})$ on all 9 orbits of $C_7 \boxtimes \overline{\mathrm{Pet}}$.

### Frustum Non-Membership in $\mathrm{TH}(C_7)$

| $\phi(C_7)$ | $r_0 = 1/\phi$ | $\max t : t\,v_{\mathrm{top}} + (1-t)\frac{\phi}{7}\mathbf{1}_7 \in \mathrm{TH}(C_7)$ | $C_7 \boxtimes \overline{\mathrm{Pet}}$ slack | $\mathrm{TH}(\overline{C_7})$ excess on $\Delta$ |
|---|---:|---:|---:|---:|
| $1+\sqrt{5} = 3.236068$ | `0.309016994` | `0.653142` | `0.000000` | `+0.025216` |
| $\Theta_{\mathrm{LB}} = 3.258840$ | `0.306857649` | `0.565346` | `0.006988` | `+0.018052` |
| $23/7 = 3.285714$ | `0.304347826` | `0.419107` | `0.015110` | `+0.009725` |
| $\vartheta(C_7) = 3.317667$ | `0.301416609` | `0.000001` | `0.024595` | `+0.000000` |

### All 19 Gate v8 Keys + $C_7 \boxtimes \overline{\mathrm{Pet}}$ (`CLARABEL` Primal-Dual)

- **Solver receipts across all 20 SDPs:** `all_status_optimal: true`, `min_solver_dual_eig = +7.45e-11` (all strictly positive, clearing Gate v8 `-1e-9`), `max_eq_residual = 2.28e-13` (clearing `1e-8`), `max_duality_gap = 1.86e-8` (clearing `1e-7`). Raw unshifted explicit dual matrix $tI+S-J$ has worst `min_explicit_dual_eig = -8.72e-9` (on `C9_sq`, reflecting default `tol_feas=1e-8`).
- **`SCS` cross-check (8 core graphs):** `max_diff = 1.43e-8`.
- **Gate v8 key status (exact vs raw `1e-12` float tolerance):**
  - `TH` baseline (`TH(Gbar)`): all 18 non-$\vartheta$ constraints hold mathematically (raw `CLARABEL` shows `~1e-9` solver-stop drifts on `P3, C4, Kbar_2..4, C7_sq, C9_sq, C7_x_Cbar7`), and **`gate3.C7_below_vartheta` fails mathematically** (margin `0.0`).
  - Finite corners `(Theta_LB, 7/Theta_LB, Petbar=2.5, Pet=4.0)` and `(Theta_LB, 7/Theta_LB, Petbar=sqrt(5), Pet=2*sqrt(5))`: satisfy all 37/37 Gate v8 inequalities numerically up to `CLARABEL`'s `~1e-8` stop tolerance (exact formulas pass 37/37), **but neither is a valid global Species-2 candidate** because no global $\otimes$-closed family $C(G)$ extending $(K(r_0), P_{\overline{C_7}}(r_0), P_{\overline{\mathrm{Pet}}}^{C_5})$ exists here.

---

## 3. Killed / What Does Not Work

- **Killed — using the $1+\sqrt{5}$ $\overline{\mathrm{Pet}}$ pinch to cut $K(r_0)$ below $\Theta_{\mathrm{LB}}$:** Because $P_{\overline{C_7}}(r_0)^\circ = K(r_0)$ and $1+\sqrt{5} < \Theta_{\mathrm{LB}}$ (`slack = 0.006988` at $\Theta_{\mathrm{LB}}$), $b_{\mathrm{Pet}}^*$ adds **zero** non-redundant cuts to $K(r_0)$ on $C_7 \boxtimes \overline{C_7}$ for any $\phi(C_7) \ge 1+\sqrt{5}$ (verified across all 39 high-sum $D_7$ orbits of $w_I$).
- **Killed — treating $P_{\overline{\mathrm{Pet}}}^{C_5}$ or $K(r_0)/P_{\overline{C_7}}(r_0)$ as a Species-2 candidate:** Neither carries a global all-graph Kronecker-closed corner definition. Setting $\phi(\overline{\mathrm{Pet}})=\sqrt{5}$ breaks $\mathrm{TH}(\overline{\mathrm{Pet}})$ on $\mathrm{Pet} \boxtimes \overline{\mathrm{Pet}}$ (`1.118034 > 1`), shifting the exact same complement-squeeze problem to $(\mathrm{Pet}, \overline{\mathrm{Pet}})$.
