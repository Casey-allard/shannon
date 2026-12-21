# p3_w14 — Global-in-$d$ Poincaré, Cheeger, and Log-Sobolev Spectral Defect on $C_7^{\boxtimes d}$

**Role:** `p3_w14` (`pod3_globald`)  
**Status:** `killed` (for breaking $\Theta(C_7) < \vartheta(C_7)$); global-in-$d$ $\Omega(1)$ / $\Omega(d)$ spectral floors on $S = \operatorname{supp}(\mathbf{1}_{\{0,1\}^d} * \mathbf{1}_I)$ are **proved** and break Bucket 27's $(3/7)^d$ local-conditioning decay in *scaling*, but do **not** contradict $\rho = \vartheta(C_7)$ and are **not** submitted as a Species 1 breakthrough candidate (`is_candidate: false`, `gate_passed: false`).

## 1. Exact Setup
For an independent set $I \subseteq \mathbb{Z}_n^d$ of $C_n^{\boxtimes d}$ ($n=7$; control $n=5$) with size $M = |I| = \rho^d$ and density $\mu_I = M/n^d$:
- Shifted forward hypercube neighborhood: $y := \mathbf{1}_{\{0,1\}^d} * \mathbf{1}_I = \mathbf{1}_S$, where $S = \bigsqcup_{u \in I} (u + \{0,1\}^d)$ is a disjoint union of $2^d$-cliques, $|S| = 2^d M$, $\mu_S = (2\rho/n)^d$, and hole set $U = \mathbb{Z}_n^d \setminus S$.
- Unnormalized product cycle-walk Laplacian $L_{\text{cyc}} = \sum_{j=1}^d L_1^{(j)}$, where $L_1 f(i) = f(i) - \frac{1}{2}(f(i+1)+f(i-1))$ has exact spectral gap $\gamma(C_n) = 1 - \cos(2\pi/n)$ (`0.690983005625` on $C_5$, `0.376510198141` on $C_7$).
- Strong-product lazy walk $K_d = \left(\frac{1}{3}(I + A_{C_n})\right)^{\otimes d}$ with dimension-free gap $\gamma(K_1) = \frac{2}{3}\gamma(C_n)$ (`0.460655337083` on $C_5$, `0.251006798761` on $C_7$).
- Lovász-weighted PSD walk $P_{\text{Lov}}^{\otimes d}$ with $P_{\text{Lov}} = \frac{\vartheta(C_n)}{n}(I_n + e_{\text{Lov}} A_{C_n})$.

## 2. What Is Proved (Written Proof)
By tensorization of variance and entropy across $j = 1, \dots, d$, combined with Diaconis–Saloff-Coste's universal 1D LSI lower bound $\rho_{\text{LS}}(C_n) \ge \frac{n-2}{n\log(n-1)}\gamma(C_n)$ (since $\mathcal{E}_{L_1} \ge \gamma(C_n)\operatorname{Var} = \gamma(C_n)\mathcal{E}_{U_n}$):
- On $C_7$: $\rho_{\text{LS}}(C_7) \ge 0.398650447537 \cdot \gamma(C_7) = 0.150095958991$ (exact closed form).
- On $C_5$: $\rho_{\text{LS}}(C_5) \ge 0.432808512267 \cdot \gamma(C_5) = 0.299063326666$ (exact closed form).

Applying Poincaré and Gross–Faber–Krahn (standard LSI) to $g = \mathbf{1}_S$ (where every vertex of $S$ has exactly $d$ internal cube edges in $C_n^d$, so $h_{\text{cyc}}(S) := \frac{|\partial_{\text{cyc}}(S, U)|}{d |S|} \in [0, 1]$ and $\mathcal{E}_{L_{\text{cyc}}}(\mathbf{1}_S, \mathbf{1}_S) = \frac{|\partial_{\text{cyc}}(S, U)|}{2 n^d}$):
1. **Poincaré Dirichlet floor (all $d \ge 1$, all $I$):**
   $$\lambda_1^D(S) \ge \gamma(C_n)(1 - \mu_S) \xrightarrow{d \to \infty} \gamma(C_7) = 0.376510198141.$$
2. **LSI / Gross–Faber–Krahn linear-in-$d$ floor (all $d \ge 1$, all $I$ with $|I| \le \vartheta(C_7)^d$):**
   $$\frac{\lambda_1^D(S)}{d} \ge \rho_{\text{LS}}(C_7)\log\!\left(\frac{7}{2\vartheta(C_7)}\right) \ge 0.008030296047, \qquad h_{\text{cyc}}(S) \ge 0.016060592094 > 0.$$
   For $d = 5, 6, 7$, `0.016060592094` strictly exceeds Bucket 27's $(3/7)^d$ local-conditioning decay (`0.014458261439`, `0.006196397759`, `0.002655599040`), and grows linearly in $d$ for $\lambda_1^D(S)$.
3. **Strong-product walk $K_d$ conductance floor (all $d \ge 1$, all $I$):**
   $$\Phi_{K_d}(S) = \frac{\mathcal{E}_{K_d}(\mathbf{1}_S, \mathbf{1}_S)}{\mu_S} \ge \gamma(K_1)(1 - \mu_S) \xrightarrow{d \to \infty} 0.251006798761.$$
4. **Note on tensorization:** Tensorization of LSI applies to the sum generator $\sum_{j=1}^d (I - K_1^{(j)})$, **not** to the product kernel $I - K_1^{\otimes d}$ (whose Dirichlet form is bounded by $1$).

## 3. What Is Numerical (Measured on $C_5$ Controls & Staged $C_7$ Records)
All witnesses passed exact zero-conflict independence and disjoint-$2^d$-cube checks (`y in {0,1}`). Exact FFT identities verified to machine precision (`parseval_x_err <= 5.6e-17`, `Q_check_err <= 3.5e-17`, `Lov_x_err <= 2.8e-17`).

| Code | $M$ | $\mu_S$ | $(3/7)^d$ | `h_cyc_S` | `lam1D(S)` | `comp(S)` | `Phi_Kd(S)` | `1 - mu_S` | `gap(G2[I])` | `LovY_nd` | `b0_y` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_d1_2` | 2 | 0.8000 | 0.42857 | 0.5000 | 0.1910 | 1 | 0.1667 | 0.2000 | 0.0000 | 0.30902 | 0.5000 |
| `C5_d2_5_lin` | 5 | 0.8000 | 0.18367 | 0.5000 | 0.5000 | 1 | 0.2222 | 0.2000 | 1.2500 | 0.00000 | 1.0000 |
| `C5_d3_10` | 10 | 0.6400 | 0.07872 | 0.5000 | 0.6910 | 1 | 0.3519 | 0.3600 | 0.7368 | 0.13734 | 0.7778 |
| `C5_d4_25_lin` | 25 | 0.6400 | 0.03374 | 0.5000 | 1.0000 | 1 | 0.3951 | 0.3600 | 0.7955 | 0.00000 | 1.0000 |
| `C5_d4_25_keyed_flat` | 25 | 0.6400 | 0.03374 | 0.5500 | 1.0855 | 1 | 0.3877 | 0.3600 | 0.7989 | 0.00000 | 1.0000 |
| `C7_d1_3` | 3 | 0.8571 | 0.42857 | 0.3333 | 0.0990 | 1 | 0.1111 | 0.1429 | 1.0000 | 0.38628 | 0.3333 |
| `C7_d2_10` | 10 | 0.8163 | 0.18367 | 0.3500 | 0.2513 | 1 | 0.1778 | 0.1837 | 0.6265 | 0.18591 | 0.5137 |
| `C7_d4_108` | 108 | 0.7197 | 0.03374 | 0.4256 | 0.7797 | 1 | 0.2874 | 0.2803 | 0.4807 | 0.06491 | 0.6315 |
| `C7_d5_367` | 367 | 0.6988 | 0.01446 | 0.4382 | 1.0276 | 1 | 0.3123 | 0.3012 | 0.4567 | 0.02805 | 0.7238 |
| `C7_d6_1109` | 1109 | 0.6033 | 0.00620 | 0.4907 | 1.2781 | 1 | 0.4022 | 0.3967 | 0.3697 | 0.04881 | 0.6250 |
| `C7_d7_3670` | 3670 | 0.5704 | 0.00266 | 0.4125 | (skip) | (skip) | 0.4344 | 0.4296 | 0.3194 | 0.07284 | 0.6798 |
| `C7_d7_3686` | 3686 | 0.5729 | 0.00266 | 0.4354 | (skip) | (skip) | 0.4316 | 0.4271 | 0.3294 | 0.06566 | 0.6810 |

Additional numerical observations:
- **1D LSI/MLSI multi-start search (`probe_spectral_bounds.py`):** Found $\rho_{\text{LS}} \approx \gamma/2$ and $\rho_{\text{MLS}} \approx 2\gamma$ on $C_5$, $C_7$, and $\overline{C_7}$ (ratio `1.0000` across 120 `L-BFGS-B` restarts + 360 skewed-spike checks; treated as numerical, not proved).
- **Inter-cube quotient $G_2[I]$:** On $C_5^{\boxtimes d}$ ($d=2,4$), $G_2[I] = K_{|I|}$ (complete graph since $\operatorname{diam}(C_5) = 2$). On $C_7^{\boxtimes d}$, `mean_deg(G_2[I]) / |I|` decays as $(5/7)^d$ (`0.440 -> 0.259 -> 0.186 -> 0.138 -> 0.101`, avoiding $\pm 3$ in all $d$ coordinates), while the weighted normalized-Laplacian gap remains $\Omega(1)$ (`0.6265 -> 0.4807 -> 0.4567 -> 0.3697 -> 0.3194 / 0.3294`).
- **Induced strong-product $C_n^{\boxtimes d}[S]$ (`probe_spectral_bounds.py`):** `C5_d4_25_lin` (`gap=0.42406`), `C5_d4_25_keyed_flat` (`gap=0.42516`), `C7_d4_108` (`gap=0.23046`).
- **Bohr clustering defect on $d=7$:** `C7_d7_3670` has `h_cyc_S = 0.4125 < 1 - mu_S = 0.4296` (below random baseline!) because `22.0%` of 1D lines are empty and `49.9%` are full (`3` vertices).
- **Non-DC Lovász Rayleigh quotient of $y$:** `LovY_nd` is `0.00000` on tight $C_5$ codes, and bounded globally by $\frac{2^d((\vartheta/n)^d - \mu_I)}{1 - \mu_S} \le \frac{(2\vartheta/n)^d}{1 - \mu_S} \to 0$ (observed `0.06566` vs bound `0.2688` at $d=7, 3686$).

## 4. What Is Killed (and Closest Closed Buckets)
**Closest buckets:** **27** (Fixed-Level Terwilliger / Lasserre-$k$), **9** (Fourier Hypercontractivity & Motzkin–Straus Saddle), **19** ($2^d$-Cube Hole-Counting), **21** (Pure $g$-Parseval Water-Filling).

**Exact kill for $\Theta(C_7) < \vartheta(C_7)$:**
1. Every global-in-$d$ Poincaré, Cheeger, and LSI isoperimetric bound on $S$ has huge slack against the upper bound $h_{\text{cyc}}(S) \le 1$ (DSC-proved LB `0.016060592094`, numerical sharp LB `0.020143702576` vs `1.0`, `62x` slack).
2. Forward hypercontractivity on $\langle \mathbf{1}_I, e^{-t L_{\text{cyc}}} \mathbf{1}_S \rangle$ gives `max(LHS - RHS) = -0.307754 < 0` on $C_7$ at $\vartheta(C_7)$ (non-contradicting for all $t \in [0.05, 5.0]$).
3. Reverse hypercontractivity on $\langle \mathbf{1}_I, e^{-t L_{\text{cyc}}} \mathbf{1}_I \rangle$ gives `max(LHS / RHS_base) = 0.735497 < 1` on $C_7$ at $\vartheta(C_7)$ (non-contradicting for all $t \in [0.1, 4.0]$).
4. **Root obstruction:** Unconstrained global Poincaré/Cheeger/LSI inequalities apply to *any* disjoint union of $2^d$-cubes of density $(2\rho/7)^d$ — they never capture the $C_7$-vs-$C_5$ odd-cycle frustration coupling $x \ge 0$ to $y = \mathbf{1}_{\{0,1\}^d} * x \le 1$. Thus they break Bucket 27's $(3/7)^d$ *scaling* without yielding a $\Theta(C_7) < \vartheta(C_7)$ obstruction. We deliberately do **not** submit `h_cyc_S >= 0.01606` as a Species 1 candidate.

## 5. Files
- `script.py` — main analysis across $C_5$ controls and $C_7$ staged records ($d=1,2,4,5,6,7$)
- `output.json` — full captured JSON output of `script.py`
- `probe_spectral_bounds.py` — multi-start 1D LSI/MLSI, forward/reverse hypercontractivity, and $C_n^{\boxtimes d}[S]$ spectral gap check
- `probe_spectral_bounds.json` — captured JSON output of `probe_spectral_bounds.py`
- `submission.json` — tournament submission record
- `README.md` — this summary
