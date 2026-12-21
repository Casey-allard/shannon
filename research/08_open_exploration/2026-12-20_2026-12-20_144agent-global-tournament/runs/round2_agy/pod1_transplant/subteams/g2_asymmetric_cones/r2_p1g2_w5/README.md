# `r2_p1g2_w5` — $\overline{C_7} \sqcup K_1$ & `Paley(17)` Minimal Dual-Corner Constraints

**Pod:** `pod1_transplant` / **Subteam:** `g2_asymmetric_cones`  
**Status:** `refuted` (refutes default-$\operatorname{TH}(\overline{G})$ extension of `POD1C-FINITE-POSET-ANSATZ` at 8 vertices; not a candidate spectral point)  
**Reproduce:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```

---

## 1. Exact Minimal Constraint Family from $\overline{C_7} \sqcup K_1$ (8 vertices)

### Refutation of `POD1C-FINITE-POSET-ANSATZ` ($c = 0.30685$)
For $H_8 = \overline{C_7} \sqcup K_1$, $\overline{H_8} = C_7 \vee K_1$ (the wheel $W_8$), and the default Lovász corner $\operatorname{TH}(C_7 \vee K_1)$ contains $b_{\mathrm{unif}} = (\frac{\vartheta(C_7)}{7}\mathbf{1}_7, 0)$ with $\vartheta(C_7) = 3.317667207394095$:
1. **Kronecker failure:** On $C_7 \boxtimes H_8$, both the diagonal size-7 independent set $I_{\mathrm{diag},7}$ (`[0,9,18,27,36,45,54]`) and its size-10 extension $I_{\mathrm{diag},10}$ (`I_diag_7 + [7,23,39]`) give
   $$c \cdot \vartheta(C_7) = 0.30685 \times 3.317667207394095 = 1.0180261825888781 > 1 \quad (+0.0180261826).$$
2. **Co-homomorphism contravariance failure:** Pullback along the inclusion $\iota : \overline{C_7} \hookrightarrow \overline{C_7} \sqcup K_1$ violates $C(\overline{C_7}) = \operatorname{TH}(C_7) \cap \{\sum b_i \le 1/c\}$ by
   $$\vartheta(C_7) - \frac{1}{c} = 0.0587459103434189 > 0.$$

### Reduction to a Single Minimal Facet
Exact $D_7$ enumeration finds **49 canonical fiber vectors** and **8 Pareto-maximal $D_7$ orbits** on $C_7 \boxtimes \overline{C_7}$ (each extending with $m_7 = 3$ on $C_7 \boxtimes H_8$):
- **1 diagonal orbit:** `[1,1,1,1,1,1,1,3]` (sum 10), $\vartheta(C_7, \mathbf{1}_7) = 3.3176672074$.
- **7 off-diagonal orbits:** all sum 9 (`sum_cbar7 = 6` + `m_7 = 3`), each **explicitly decomposed as a sum of 3 edges of $C_7$** (see `output.json`), so every one satisfies $m_{\mathrm{offdiag}} \cdot b_G + 3 b_7 \le 3$ on all of
  $$\operatorname{STAB}(H_8)^\circ = \{b \in \mathbb{R}_+^8 : b_i + b_{i+1} + b_7 \le 1 \;\;\forall i \in \mathbb{Z}_7\}.$$

Hence, on top of $\operatorname{STAB}(H_8)^\circ$, the entire $C_7 \boxtimes H_8$ constraint induced by $c\mathbf{1}_7 \in C(C_7)$ reduces without loss to the **single linear inequality**
$$\sum_{i=0}^{6} b_i + 3 b_7 \le \frac{1}{c}.$$
On the uniform ray $(\lambda \frac{\vartheta(C_7)}{7}\mathbf{1}_7, 1-\lambda) \in \operatorname{TH}(C_7 \vee K_1)$, this caps the slice at exact
$$\lambda_{\max}(c) = \frac{1/c - 3}{\vartheta(C_7) - 3} = \begin{cases} 0.8150709013205153 & (c = 0.30685), \\ 0.8148173582959511 & (c = 1/\Theta_{\mathrm{LB}, d=700} = 0.3068575838029584). \end{cases}$$

---

## 2. Exact Minimal Constraint Family from `Paley(17)` ($1 + \sqrt{5}$)

`Paley(17)` ($\mathrm{QR}_{17} = \{1,2,4,8,9,13,15,16\}$) is verified $\mathrm{SRG}(17,8,3,4)$ and self-complementary via $x \mapsto 3x \pmod{17}$:
- **Exact independence number (HiGHS MILP, exact):** $\alpha(C_7 \boxtimes \mathrm{Paley}(17)) = 10$, giving uniform pinch $10/\sqrt{17} = 2.42535625036333$.
- **Exact induced $H_6 = \overline{C_5 + \mathrm{pendant}}$:** `[0,3,9,4,7,5]` in `Paley(17)` (complement of `[0,1,3,7,8,13]` mapped by $\times 3 \pmod{17}$), matching the exact same $H_6$ core `[4,2,6,7,3,9]` in $\overline{\mathrm{Pet}}$.
- **Realized size-7 witness in $C_7 \boxtimes \mathrm{Paley}(17)$:** `[(0,0),(2,0),(3,3),(4,9),(5,4),(6,7),(1,5)]` gives multiplicity $m_6 = [2,1,1,1,1,1]$ on $H_6$.
- **Closed-form GLS primal & dual proof of $1 + \sqrt{5} = 3.23606797749979$:**
  - Primal vector $b_6^* = \big(\tfrac{1}{\sqrt{5}}, \tfrac{1}{\sqrt{5}}, \tfrac{1}{\sqrt{5}}, \tfrac{1}{\sqrt{5}}, \tfrac{1}{\sqrt{5}}, 1 - \tfrac{1}{\sqrt{5}}\big) \in \operatorname{TH}(C_5 + \mathrm{pendant})$ (exact Gram matrix `min_eig = -3.620e-16`), attaining $\langle m_6, b_6^*\rangle = 1 + \sqrt{5}$.
  - Dual matrix $Y$ (`Y[0,5] = -(sqrt(5)-1)/sqrt(2)`, `Y[1,2]=Y[2,3]=Y[3,4]=-1`) has `max_eig_err = 4.441e-16`.
  - Margin at $c = 0.30685$: $c(1+\sqrt{5}) = 0.9929874588958105 < 1$ (margin `0.0070125411`); boundary $c_{\max} = (\sqrt{5}-1)/4 = 0.3090169943749474$.
  - Non-uniform lift over uniform pinch: $+0.8107117271364599$.
- **Induced asymmetric-ray facet on $C(C_7)$ (over all $D_7$ rotations of the $H_6$ packing):**
  $$\frac{1}{\sqrt{5}} \sum_{u=0}^{6} b_u + \left(1 - \frac{2}{\sqrt{5}}\right) \max_{u \in \mathbb{Z}_7} b_u \le 1.$$
  Strictly tighter than the uniform $\overline{C_7}$ diagonal facet $\frac{\vartheta(C_7)}{7}\sum b_u \le 1$ whenever
  $$\frac{\max_u b_u}{\sum_u b_u} > \frac{\vartheta(C_7)/7 - 1/\sqrt{5}}{1 - 2/\sqrt{5}} = 0.2532741427688752$$
  (verified on `R6_edge_apex = [1,1,0,0,0,0,0]`: `Paley17_H6 = 1.000000` vs `Cbar7K1_unif = 1.054958`).
- **Complement of $N_{\mathrm{bar}}(0)$:** induces the Möbius ladder $M_8$ with $\vartheta(M_8) = 2 + \sqrt{2} = 3.4142135624$, but `1_8` is unrealizable in $C_7 \boxtimes \mathrm{Paley}(17)[N_{\mathrm{bar}}(0)]$.

---

## 3. CLARABEL Feasibility Receipts (`12/12` Clean)

All 12 CLARABEL solves in `output.json` (`section4_solver_receipts`) return `status = "optimal"`, `min_dual_eig >= -1e-9`, `max_eq_residual <= 1e-8`, and `duality_gap <= 1e-7`:

| Receipt | Objective / `min delta` | Dual / Exact | Gap | `min_dual_eig` | `max_eq_res` |
|---|---:|---:|---:|---:|---:|
| `theta_c7` | `3.3176672073` | `3.3176672074` | `6.53e-11` | `-4.50e-11` | `4.71e-14` |
| `theta_cbar7` | `2.1099162642` | `2.1099162642` | `2.07e-13` | `-4.88e-12` | `2.22e-16` |
| `theta_c7vk1` | `3.3176672074` | `3.3176672073` | `9.29e-11` | `-1.54e-10` | `3.94e-12` |
| `lambda_max_slice_pod1c` | `0.8150709013` | `0.8150709013` | `2.89e-13` | `-1.10e-10` | `1.17e-12` |
| `theta_C5p_m6` | `3.2360679778` | `3.2360679775` | `3.45e-10` | `-1.31e-10` | `6.56e-14` |
| `theta_Pbar17_m6` | `3.2360679778` | `3.2360679775` | `3.44e-10` | `-1.31e-10` | `6.87e-13` |
| `theta_Pet_m7` | `3.2360679778` | `3.2360679775` | `3.45e-10` | `-1.28e-10` | `5.17e-13` |
| `theta_M8_Nbar0` | `3.4142135624` | `3.4142135626` | `2.10e-10` | `-4.24e-11` | `5.70e-14` |
| `System_A_POD1C_default_TH_H8` | **`0.0180261827`** (`INFEASIBLE`) | `0.0180261826` | `1.35e-10` | `-7.05e-10` | `2.91e-11` |
| `System_B_repaired_H8_and_Paley17_c_pod1c` | `0.0` (feasible) | `0.0` | `0.0` | `-6.39e-10` | `3.58e-12` |
| `System_B_repaired_H8_and_Paley17_c_lb_d700` | `0.0` (feasible) | `0.0` | `0.0` | `-6.02e-10` | `1.85e-11` |
| `System_C_Paley17_H6_boundary_c_max` | `0.0` (feasible) | `0.0` | `0.0` | `-2.37e-10` | `8.75e-12` |

*(For `lambda_max_slice_pod1c` and `System_A..C`, `min_dual_eig` reports the PSD Gram variable's minimum eigenvalue and `dual_value` is the analytic dual bound; all GLS/dual SDP pairs solve both primal and dual explicitly.)*

---

## 4. Epistemic Classification
- **Proved (written proof + exact matrix/decomposition):** reduction of all 8 $D_7$ orbits of $C_7 \boxtimes (\overline{C_7} \sqcup K_1)$ to $\sum_{i=0}^6 b_i + 3b_7 \le 1/c$; exact refutation of default-$\operatorname{TH}$ `POD1C` extension at 8 vertices; induced $H_6 \hookrightarrow \mathrm{Paley}(17)$ and $H_6 \hookrightarrow \overline{\mathrm{Pet}}$; closed-form $b_6^* \in \operatorname{TH}(C_5+\mathrm{pendant})$ Gram matrix and dual $Y$ matrix achieving $1+\sqrt{5}$; asymmetric-ray facet $(1/\sqrt{5})\sum b_u + (1-2/\sqrt{5})\max b_u \le 1$ and exact crossover `0.2532741428`.
- **Computer-assisted (exact MILP):** $\alpha(C_7 \boxtimes \mathrm{Paley}(17)) = 10$.
- **Numerical (CLARABEL, `12/12` clean):** all SDP/LP receipts in `output.json`.
- **Open / NOT claimed:** `System_B`/`System_B_lb`/`System_C` are finite-poset feasibility receipts only, not a global Vrana spectral point; exhaustively proving $\max_{I \in \mathcal{I}(C_7 \boxtimes \mathrm{Paley}(17))} \vartheta(\overline{\mathrm{Paley}(17)}, m(I)) \le 1+\sqrt{5}$ over all independent sets of $C_7 \boxtimes \mathrm{Paley}(17)$ is not claimed here.
