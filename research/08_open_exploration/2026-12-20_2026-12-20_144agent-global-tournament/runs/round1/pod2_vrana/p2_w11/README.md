# `p2_w11` — Weighted Homogeneous Polynomial Stability Corner (`pod2_vrana`)

**Status:** `numerical` (`is_candidate: true`, `gate_passed: true` in `3.14s` via `checks/verify_candidate.py`)  
**Closest obstruction buckets:** Buckets **6** (Higher-Degree Polynomial & Tensor Cones), **14** (Clique 3-Tensor Functor $T_G^{(3)}(c)$), and **24** (Scalar Strong-Product 3-Tensor Functors).

> **Honest scope:** Passing `verify_candidate.py` means *eligible for Round-2 adversarial verification*, **not** a proof that $\Theta(C_7) \le 3.299832$. Read the finite-$d$ bifurcation warning below.

---

## 1. Candidate Passing Gates 1–3 (`evaluate.py` + `manifest.json` + `gate_result.json`)

For a graph $G=(V,E)$ on $n$ vertices and $a = 1.75$, define the entrywise-nonnegative symmetric degree-3 clique tensor $T_G(a) \in \mathbb{R}^{n\times n\times n}$ by
$$T_G[i,i,i] = 1, \qquad T_G[i,i,j] = T_G[i,j,i] = T_G[j,i,i] = \frac{a}{3} \quad (\{i,j\} \in E), \qquad 0 \text{ otherwise},$$
and the Motzkin–Straus simplex-min functional
$$\phi_3^{\min}(G; T) := \left(\min_{x \in \Delta_n} \sum_{i,j,k} T[i,j,k]\, x_i x_j x_k\right)^{-1/2},$$
evaluated on strong products $G \boxtimes H$ using the exact Kronecker tensor product $T_G \otimes T_H$.

- **Gate 1 (Validity & Submultiplicativity):** $\overline{K}_2=2.0$, $\overline{K}_3=3.0$, $\overline{K}_4=4.0$; $C_5^{\boxtimes 2}=5.555556 \le C_5^2$, $C_7^{\boxtimes 2}=10.888889 \le C_7^2$, $C_7\boxtimes\overline{C_7}=8.166667 \le C_7\cdot\overline{C_7}$ (all exact equality to `1e-15`).
- **Gate 2 ($C_5$):** $C_5 = 2.35702260 \ge \sqrt{5} = 2.23606798$.
- **Gate 3 ($C_7, \overline{C_7}$ & Duality):** $C_7 = 3.29983165 < \vartheta(C_7) = 3.31766721$ (margin `+0.017836`), $\overline{C_7} = 2.47487373 > \vartheta(\overline{C_7}) = 2.10991626$ (margin `+0.364957`), $C_7 \cdot \overline{C_7} = 8.166667 \ge 7$.
- **Why not closed by Buckets 6, 14, 24:** Bucket 6 tested raw $\mathcal{COP}_3$ (`psi_3(C5)=2.001, psi_3(C7)=3.018`) and signed SOS $\mathcal{K}_{3,\text{SOS}}$ (negative slot-misalignment blow-up); Buckets 14 and 24 restricted to `0-1` scalar 3-tensor functors evaluated under Strassen's quantum functional $F_{(1/3,1/3,1/3)}$ (locked at `7.000` or `6.349`). This uses a continuous real weight $a = 1.75$ and $\phi_3^{\min}$.

### Exact Finite-$d$ Bifurcation Warning (`bifurcation_d1_to_d6.json`)

Using exact reverse-mode adjoint MW / SLSQP continuation seeded from the repo's verified record codes (`M=10, 108, 367, 1109`), the threshold $a_{\text{crit}}(d)$ where a sparse fattening of an independent set beats the uniform value $(49/(1+2a))^{d/2}$ **decreases monotonically with $d$**:

| $d$ | $n=7^d$ | Witness $M$ | $a_{\text{crit}}(d)$ | $\phi_1(a_{\text{crit}})$ | $a=1.75$ excess | $a=1.80$ excess |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 3 | `≈ 1.8608` (Hessian `1.870469`) | `3.2215` | `0.0000` | `0.0000` |
| 2 | 49 | 10 | `≈ 1.8027` | `3.2618` | `0.0000` | `0.0000` |
| 3 | 343 | 33 (`z2_x_u`) | — | — | `0.0000` | `0.0000` |
| 4 | 2,401 | 108 | `≈ 1.797` | `3.2659` | `0.0000` | **`+0.16728` (fail, nnz=302)** |
| 5 | 16,807 | 367 | `≈ 1.782` | `3.2766` | `0.0000` | **`+5.3883` (fail, nnz=566)** |
| 6 | 117,649 | 1,109 (`10` iters) | — | — | `0.0000` | **`+2.831` (fail, nnz=5741)** |

At $a = 1.79$ on $d = 5$, the fattened `M=367` basin (`nnz=638`) already beats uniform by `+2.5813` (`376.9733 > 374.3920`). At $a = 1.75$, uniform remains optimal across $d = 1..6$, making $d \ge 7$ (or sharper non-uniform $d=5,6$ searches) the primary Round-2 falsifier.

---

## 2. What Is Proved (Exact Analytical Results)

1. **Degree-$k$ Vrana stability corner validity (Family E):** For any clique-supported homogeneous degree-$k$ tensor $T$ with $T_{i\dots i} = 1$,
   $$C_k(G; T) := \left\{b \in \mathbb{R}_+^n : \left(\sum_{i=1}^n b_i^{(k-1)/k} x_i\right)^k \le T[x^{\otimes k}] \;\forall x \in \mathbb{R}_+^n\right\} \subseteq \operatorname{STAB}(G)^\circ$$
   (plug $x_i = b_i^{1/k}$ on any independent set $I$), with exact uniform radius $c = (\min_\Delta T[x^{\otimes k}])^{1/(k-1)} = 1/\phi_k^{\min}(G; T)$.
2. **Exact non-validity of the uniform formula for $a > 1.5$:** For $C_n$, $\phi_{\text{unif}}(C_n; a) = n/\sqrt{1+2a} < (n-1)/2 = \alpha(C_n)$ for all odd $n > \sqrt{1+2a}/(\sqrt{1+2a}-2)$. At $a = 1.75$, $C_{19}$ gives $19/\sqrt{4.5} = 8.956686 < 9 = \alpha(C_{19})$. At $a = 1.5$, $\phi_{\text{unif}}(C_n) = n/2 = \bar{\chi}_f(C_n)$ (Bucket 1).
3. **Exact Fourier cubic symbol:** $\hat{T}_7(\xi_1,\xi_2,\xi_3) = 1 + \frac{2a}{3}\sum_r \cos(2\pi\xi_r/7)$. On $(3,3,1)$ ($\sum=0\bmod 7$), $\hat{T}_7(3,3,1) = 1 - 0.785632\,a < 0$ for $a > 1.27286$ (`-0.374856` at $a=1.75$).
4. **Exact $d=1$ Hessian threshold on $C_7$:** $H(u) = \frac{2}{7}((3+2a)I + 2a A_{C_7}) \succeq 0 \iff a \le \frac{3}{2(2\cos(\pi/7)-1)} = 1.87046941$.
5. **Exact scaled Gurvits capacity failure on non-VT graphs:** On $K_2 \sqcup K_1$ ($n=3, \alpha=2$) with $p = x_1^3+x_2^3+x_3^3+3(x_1^2x_2+x_1x_2^2)$, $\operatorname{Cap}(p) = 3\cdot 4^{2/3} \approx 7.5595$, so $(27/\operatorname{Cap})^{1/2} = 1.8899 < 2 = \alpha(G)$.
6. **Exact $\varepsilon=0$ degree-4 MatPSD collapse:** For any non-edge $\{i,j\}$, the `1x1` principal submatrix of $M - \mu J$ at $(i,j)$ is $-\mu \ge 0 \implies \mu \le 0$ (attained at $\mu=0$). For $\varepsilon > 0$ and clique-only off-diagonals, $1/\mu = \mathbf{1}_{\text{core}}^T M_{\text{core}}^{-1}\mathbf{1}_{\text{core}} + |\overline{\vec{E}}|/\varepsilon$.

---

## 3. What Was Killed (`script.py` + `output.json`)

- **Graph-level $p_{G\boxtimes H}$ (all 16 degree-3 & degree-4 specs):** Fails Gate 1 submultiplicativity in every Gate 2–3 window tested (e.g., `deg3_window_sym_s1.85`: `C5_sq_graph = 6.2894 > 5.3191`, `C7_sq_graph = 12.3273 > 10.4255`).
- **Signed-slot / oriented / signed-nonedge degree-3 tensors:** Signing slots at fixed sum $s=1.75$ strictly worsens tensor closure (`(2.2,-0.45,0)` gives `C7_sq_tensor = 11.0879 > 10.8889`; `(1.5,1.5,-1.25)` gives `11.2110 > 10.8889`). Setting $b=6$ ($K_m=1$) at $a=1.75$ breaks `C7_x_Cbar7_tensor` (`7.4702 > 7.4503`).
- **Degree-3 $a \ge 1.79$ on $T_7(a)^{\otimes d}$:** Killed explicitly at $d=2,4,5,6$ (table above).
- **Complex-torus Mahler measure $M(p_G)$ (Family B):** Fails Gate 1 on all 4 tested degree-3/4 specs ($\overline{K}_2 \approx 0.99 < 2$, $\overline{K}_3 \approx 1.38 < 3$, $\overline{K}_4 \approx 1.52 < 4$).
- **Degree-4 matrix-flattened PSD corner SDP (Family C, `CLARABEL`):** Fails Gate 3 for all $\varepsilon \in \{0.25, 0.5, 1.0, 1.5, 2.0, 4.0\}$ (best `C7 = 5.3693` at $\varepsilon=0.25$, `5.5963` at $\varepsilon=1.0$, `6.4244` at $\varepsilon=4.0$); $\varepsilon < 1$ also fails Gate 1 on $\overline{K}_m$.
- **Hyperbolicity along $e=\mathbf{1}_n$ (Family D):** `0/40` real-rooted directions across the entire Gate 2–3 window for both degree-3 and degree-4 on $C_7$ and $\overline{C_7}$; Hessian on $\mathbf{1}^\perp$ is strictly positive definite for $a < 1.870469$ (opposite to hyperbolic signature `(1, n-1)`).
- **Vrana $C_3$ corner with $b=0.2$ at $a=1.85$ (Family E):** Breaks `C7 x Cbar7` Kronecker closure (`0.135937 < 0.137085`).

---

## 4. Files

- `script.py` — full Families A–E experiment (`output.json`).
- `evaluate.py` + `manifest.json` + `gate_result.json` — 60-second Species-2 candidate & gate result (`passed: true`, `3.14s`).
- `bifurcation_d1_to_d6.json` — exact $a_{\text{crit}}(d)$ measurements on $C_7^{\boxtimes d}$ ($d=1..6$).
- `submission.json` — tournament submission record.
