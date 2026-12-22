# Team `Beta-NonMatrix-Asymmetric-Functional` — Chunk 12 Report

**Program:** Dual-Frontier First-Principles Program for $\Theta(C_7)$ (`chunk12/beta_nonmatrix_asym/`)  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`  
**Runtime:** `295.92 s`, exit `0`, **zero warnings under `-W error`** (`-m py_compile` clean)  
**Deliverables:** [script.py](script.py) · [results.json](results.json) (`235.0 KB`, strict RFC 8259 JSON, `allow_nan=False`, zero arbitrary `time_limit` caps) · [REPORT.md](REPORT.md)  
**Constants:** $\vartheta(C_7) = 3.3176672074$, $\vartheta(\overline{C_7}) = 2.1099162642$, $\vartheta(C_5) = \sqrt{5} = 2.2360679775$, $\vartheta(H_1) = \vartheta(\overline{C_9}) = 2.0641777863$, $\vartheta(\overline{H_1}) = \vartheta(C_9) = 4.3600895675$, $\vartheta(H_8) = 3.3016943763$, $\vartheta(C_{13}) = 6.4041685666$, $\Theta_{\mathrm{LB}}(C_{23}) = 3.2588407547$.

---

## Executive Summary

| Candidate Family | Verdict | Headline Certified Result |
|---|---|---|
| **Family 1 — Asymmetric / Non-Signaling / Quantum & Projective-Rank Functionals** | **`PROVED` + `REFUTED`** (no sub-$\vartheta(C_7)$ UB) | Proved **four exact theorems**: (1A) $\xi_f(C_{2m+1}) = \frac{2m+1}{m} = \bar\chi_f(\overline{C_{2m+1}})$ for all $m \ge 2$ (`C_5=2.5, C_7=7/3, C_9=9/4, C_11=11/5, C_13=13/6`); (1B) $\vartheta(G) \le \vartheta^+(G) \le \xi_f(\overline{G}) \le \bar\chi_f(G)$; (1C) $\operatorname{rk}_+(G)=\bar\chi(G)$, $\operatorname{rk}_{+,f}(G)=\bar\chi_f(G)$, and $\operatorname{rk}_{\mathrm{psd}}^{\mathbb{F}}(G) = \operatorname{minrk}_{\mathbb{F}}(G)$ for $\mathbb{F}\in\{\mathbb{R},\mathbb{C}\}$ (`G_27` hits `7 < 9`); (1D) **$\xi_f(\overline{G}) \ge n/2$ for every triangle-free $G$**, locking **$\xi_f(\overline{C_{2m+1}}) = \frac{2m+1}{2} = \bar\chi_f(C_{2m+1})$** for all $m \ge 2$ (`C_7: 3.5 > 3.317667`). Non-matrix 3-moment SDP $\xi_{\mathrm{loc}}(\overline{G})$ hits exact $\bar\chi_f(G)$ on **all 9** tested graphs (including non-triangle-free $\overline{C_7}, H_1, H_8$). Also confirmed $\vartheta' = \vartheta = \vartheta^+$ across all 14 Gate v9 graphs (max gap `1.02e-7`), $\alpha_{\mathrm{NS}}=\bar\chi_f$, $\vartheta_{\mathrm{NS}}=\vartheta$, $\alpha_q \le \alpha^* \le \vartheta$ (lower direction), and skew/Hermitian collapse. |
| **Family 2 — Non-Hilbert Operator-Space (`cb`/Haagerup/`γ_2`), Schatten-$p$, Banach $\ell_p\to\ell_p$, $\mathcal{B}_p$, & Stable Rank** | **`PROVED` + `REFUTED`** (strictly $\ge \vartheta$ or fails Gate 1) | (2a) $\sigma_p(G) = \inf\{\|B\|_{S_p}: B_{ij}=1\text{ on }i=j\text{ or }\overline{E}\}$ fails Gate 1 (`K_2 = 2^{1/p} > 1` for $p < \infty$), and even at $p = \infty$ fails $\boxtimes$-submultiplicativity (`C_5^2: 7.725425 > 5.0`, `H_1: 2.156973 > 2.064178`, `H_8: 3.304578 > 3.301694`) because $|\lambda_{\min}(B)| > \lambda_{\max}(B)$. (2b) $\beta_1(G)=\beta_\infty(G)=n-\delta(G)$ fails $\boxtimes$-submultiplicativity (`C_5^2: 17 > 3^2=9`). (2c) New **$\boxtimes$-submultiplicative** Banach-inverse functional $\mathcal{B}_p(G) = \inf\{n^{1-1/p}\|M^{-1}\mathbf{1}\|_p : M \succ 0, M_{ii}=1, M_{\overline{E}}=0\}$ satisfies **$\mathcal{B}_p(G) \ge \vartheta(G)$ for ALL $G$ and ALL $p \in [1,\infty]$**, equals $\vartheta(G)$ on all VT graphs, strictly **separates upward** on non-VT `H_8` (`B_1=3.301694`, `B_2=3.377579`, `B_inf=3.792805`), and collapses to `0` without $M \succ 0$ (`C_5` at $c=1000$: `0.002499`). (2d) $\gamma_2^{\mathrm{fit}}(\overline{K_m})=1<m$, $\sqrt{\gamma_2^*(I_n)}=\sqrt{n}>1$. (2e) Stable Schatten-$p$ rank $\mathcal{S}_p(K_n\sqcup K_1) \le 1 + n^{-p} < 2$ fails $\alpha$ for **all** $p > 0$ (Haemers $p = 0$ is isolated). |
| **Family 3 — Exact Minimal-Poset Vrana Asymptotic-Spectrum Axiom Analysis on `S = {K_2, P_6, C_5, C_7, C̄_7, H_1, H̄_1, K_1, H_8}`** | **`PROVED` + `EXACT_NUMERICAL`** | All `9×9 = 81` ordered pairs decided with **zero time limits** (`YES=45`, `NO=36`, `36` strict edges): **`S` is a TOTAL 9-ELEMENT CHAIN** $K_2 < H_1 < \overline{C_7} < C_5 < P_6 < H_8 < C_7 < \overline{H_1} < K_1$ (and $\overline{H_8} \equiv P_6 \equiv \overline{K_3}$). Exact `HiGHS` MILP on 20 strong products proves `α(H_8^2)=10` ($\phi(H_8)\ge\sqrt{10}=3.162278$), `α(H̄_1^2)=18` ($\phi(\overline{H_1})\ge 3\sqrt{2}=4.242641$), `α(C_7⊠H_8)=10`, `α(C_5⊠H_8)=7`, `α(H̄_1⊠C_7)=13`, `α(H̄_1⊠C_5)=9`, `α(H̄_1⊠C̄_7)=9`. Log-linear LP (`feasible: True`) maps the exact contracting-point envelope for $\phi(C_7) \in [3.258841, 3.317667]$. |

> **Calibration Note on `K_2` and `G_27`:** In standard adjacency conventions, `K_2` has $\alpha(K_2)=\vartheta(K_2)=\bar\chi_f(K_2)=1$ (while its complement $\overline{K_2}$ has $\alpha=\vartheta=\bar\chi_f=2$; Gate 1 checks on $\overline{K_2},\overline{K_3}$ are explicitly verified in `results.json`). For Haemers $G_{27} = \mathrm{SRG}(27,10,1,5)$, [scripts/calibration_suite.py](../../../../scripts/calibration_suite.py) certifies $\vartheta(G_{27}) = 9.0$ and $\operatorname{minrk}_{\mathbb{R}}(G_{27}) = 7.0$ (`rank(I - G_27) = 7`), so any valid $\phi \in \Delta(\mathcal{G})$ obeys $\alpha(G_{27})=6 \le \phi(G_{27}) \le \mathcal{H}_f^{\mathbb{R}}(G_{27}) \le 7 < 9 = \vartheta(G_{27})$. Also exact $\vartheta(C_{13}) = 13\cos(\pi/13)/(1+\cos(\pi/13)) = 6.4041685666$ (both `CLARABEL` and `SCS` agree to `3.65e-9`).

---

## 1. Family 1 — Asymmetric / Non-Signaling / Quantum & Projective-Rank Functionals

### 1.1 Four Exact Theorems (`PROVED`)
1. **Theorem 1A ($\xi_f(C_{2m+1}) = \frac{2m+1}{m} = \bar\chi_f(\overline{C_{2m+1}})$ for all $m \ge 2$):**  
   For rank-$r$ orthogonal projectors $P_i$ in $\mathbb{C}^d$ ($d = 2r+s$) with $P_i P_{i+1} = 0$, $V_i, V_{i+2} \subseteq V_{i+1}^\perp$ (dim $r+s$) implies $\dim(V_i \cap V_{i+2}) \ge r - s$. Inducting along $V_0, V_2, \dots, V_{2m}$ gives $\dim(V_0 \cap V_2 \cap \dots \cap V_{2m}) \ge r - ms$. Since $V_0 \perp V_{2m}$, $r - ms \le 0 \implies d/r \ge 2 + 1/m$. Matched identically by the cyclic diagonal projector $P_i = \sum_{t=0}^{m-1} |e_{i+2t}\rangle\langle e_{i+2t}|$ in $\mathbb{C}^{2m+1}$ (`max_edge_prod = 0` verified for $m = 2..6$: `C_5=2.5`, `C_7=7/3`, `C_9=9/4`, `C_11=11/5`, `C_13=13/6`).
2. **Theorem 1B ($\vartheta(G) \le \vartheta^+(G) \le \xi_f(\overline{G}) \le \bar\chi_f(G)$ for all $G$):**  
   Given a $(d,r)$-projective rep of $\overline{G}$ ($P_u P_v = 0$ on $\overline{E}(G)$), set $B_{uv} = \frac{1}{r}\operatorname{tr}(P_u P_v)$ and $M = \frac{d}{r} B$. Because $P_u, P_v \succeq 0$, $B_{uv} \ge 0$ everywhere, $B_{uu}=1$, $B_{\overline{E}}=0$, and $|w_u\rangle = \sqrt{d/r}(P_u \otimes I)|\psi\rangle$ (with $|\psi\rangle = \frac{1}{\sqrt{d}}\sum_i |e_i e_i\rangle$) gives $\langle \psi | w_u \rangle = \sqrt{r/d}$ and $M \succeq J$. Thus $M$ is dual-feasible for Szegedy's $\vartheta^+(G) = \min\{\lambda : M \succeq J, \operatorname{diag}(M)=\lambda, M_E \ge 0, M_{\overline{E}} = 0\}$, proving $\vartheta(G) \le \vartheta^+(G) \le d/r$.
3. **Theorem 1C (Nonnegative & PSD Rank Exact Identities):**
   - **$\operatorname{rk}_+(G) = \bar\chi(G)$ and $\operatorname{rk}_{+,f}(G) = \bar\chi_f(G)$:** If $M = \sum_{a=1}^r u_a v_a^T$ ($u_a, v_a \ge 0$) satisfies $M_{uu}=1$ and $M_{\overline{E}}=0$, then $C_a := \operatorname{supp}(u_a) \cap \operatorname{supp}(v_a)$ is a clique of $G$ for every $a$ and $\bigcup_a C_a = V(G)$.
   - **$\operatorname{rk}_{\mathrm{psd}}^{\mathbb{F}}(G) = \operatorname{minrk}_{\mathbb{F}}(G)$ ($\mathbb{F}\in\{\mathbb{R},\mathbb{C}\}$):** For $\langle A_u, B_v\rangle = \delta_{uv}$ on $u=v$ or $uv \notin E(G)$ with $A_u, B_v \succeq 0$, spectral decompositions $A_u = \sum_p a_{up}a_{up}^T, B_v = \sum_q b_{vq}b_{vq}^T$ give $a_{up}^T b_{vq} = 0$ on $\overline{E}(G)$ for all $(p,q)$, and picking $(p_u,q_u)$ with $a_{up_u}^T b_{uq_u} \neq 0$ yields a Haemers matrix of rank $\le r$. Conversely, $M = U^T V$ lifts via $A_u = u_u u_u^T, B_v = v_v v_v^T$ with $\langle A_u, B_v\rangle = (u_u^T v_v)^2$. Verified on `G_27`: `rank=7`, `recon_err=2.70e-15`, `max_nonedge_psd_inner=7.29e-30`, `diag ∈ [1-2.4e-15, 1+3.0e-15]`.
4. **Theorem 1D ($\xi_f(\overline{G}) \ge n/2$ for every triangle-free $G$, hence $\xi_f(\overline{C_{2m+1}}) = \frac{2m+1}{2} = \bar\chi_f(C_{2m+1})$):**  
   For any independent set $I \subseteq N_G(i)$ (a clique of $\overline{G}$), $\sum_{j\in I} P_j \preceq I_d$ implies $\sum_{j\in I} B_{ij} = \frac{1}{r}\operatorname{tr}(P_i \sum_{j\in I} P_j P_i) \le 1$. When $G$ is triangle-free, $N_G(i)$ itself is independent, so $\sum_j B_{ij} \le 2$ and $\mathbf{1}^T B \mathbf{1} \le 2n$. By Schur complement of $M_0 = \begin{pmatrix}\tau & \mathbf{1}^T\\\mathbf{1}&B\end{pmatrix} \succeq 0$, $\tau \ge \frac{n^2}{\mathbf{1}^T B \mathbf{1}} \ge \frac{n}{2}$. Matched by $P_i = |e_i\rangle\langle e_i| + |e_{i+1}\rangle\langle e_{i+1}|$ in $\mathbb{C}^{2m+1}$ (`max_nonedge_prod = 0`, verified $m = 2..6$: **`C_7: 3.5 > 3.317667`**, `C_5: 2.5`, `C_9: 4.5`, `C_11: 5.5`, `C_13: 6.5`).

### 1.2 Non-Matrix 3-Moment Asymmetric SDP $\xi_{\mathrm{loc}}(\overline{G})$ & 14-Graph Screen
We formulate the free-signed 3-moment projective-rank SDP $\xi_{\mathrm{loc}}(\overline{G}) \le \xi_f(\overline{G})$ using $M_0 = \begin{pmatrix}\tau&\mathbf{1}^T\\\mathbf{1}&B\end{pmatrix} \succeq 0$, $B \ge 0$, $B_{\overline{E}}=0$, $T_{ijk} = \frac{1}{r}\operatorname{tr}(P_i P_j P_k)$ (free sign, totally symmetric over real projectors), $T^{(i)}[N[i],N[i]] \succeq 0$, row clique bounds $\sum_{j\in I} B_{ij} \le 1$, and full clique-localizing PSD constraints $M_{\mathrm{loc}}(I) \succeq 0$ for every maximal independent set $I$ of $G$.

| Graph | $n$ | $\alpha$ | $\vartheta'$ | $\vartheta$ | $\vartheta^+$ | `SCS` diff ($\vartheta$) | $\xi_{\mathrm{loc}}(\overline{G})$ (`CLARABEL`) | `SCS` diff ($\xi_{\mathrm{loc}}$) | $\bar\chi_f$ | `tris` / `mis` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K_2` | `2` | `1` | `1.000000` | `1.000000` | `1.000000` | `7.9e-9` | **`1.000000`** | `7.8e-7` | `1.000000` | `0 / 2` |
| `P_6` | `6` | `3` | `3.000000` | `3.000000` | `3.000000` | `1.0e-8` | **`3.000000`** | `6.7e-7` | `3.000000` | `0 / 5` |
| `C_5` | `5` | `2` | `2.236068` | `2.236068` | `2.236068` | `1.8e-9` | **`2.500000`** | `1.0e-8` | `2.500000` | `0 / 5` |
| `C_7` | `7` | `3` | `3.317667` | `3.317667` | `3.317667` | `7.7e-9` | **`3.500000`** | `2.0e-7` | `3.500000` | `0 / 7` |
| `Cbar_7` | `7` | `2` | `2.109916` | `2.109916` | `2.109916` | `1.6e-7` | **`2.333334`** | `4.7e-7` | `2.333333` | `7 / 7` |
| `C_5^2` | `25` | `5` | `5.000000` | `5.000000` | `5.000000` | `1.8e-9` | *(≥ 5.0)* | — | `6.250000` | — |
| `C_7^2` | `49` | `10` | `11.006916` | `11.006916` | `11.006916` | — | *(≥ 11.007)* | — | `12.250000` | — |
| `C_7⊠Cbar_7` | `49` | `7` | `7.000000` | `7.000000` | `7.000000` | — | *(≥ 7.0)* | — | `8.166667` | — |
| `H_1` (`Cbar_9`) | `9` | `2` | `2.064178` | `2.064178` | `2.064178` | `1.4e-8` | **`2.250000`** | `9.0e-8` | `2.250000` | `30 / 9` |
| `Hbar_1` (`C_9`) | `9` | `4` | `4.360090` | `4.360090` | `4.360090` | `9.8e-9` | **`4.500000`** | `1.4e-7` | `4.500000` | `0 / 12` |
| `H_8` | `8` | `3` | `3.301694` | `3.301694` | `3.301694` | `3.4e-8` | **`3.500000`** | `4.8e-8` | `3.500000` | `2 / 8` |
| `K_1` (`81`) | `81` | `9` | `9.000000` | `9.000000` | `9.000000` | exact | *(≥ 9.0)* | — | `10.125000` | — |
| `G_27` | `27` | `6` | `9.000000` | `9.000000` | `9.000000` | `9.2e-8` | *(≥ 9.0)* | — | — | — |
| `C_13` | `13` | `6` | `6.404169` | `6.404169` | `6.404169` | `3.7e-9` | **`6.500000`** | *(clar opt)* | `6.500000` | `0 / 39` |

- **Gate 1 on $\overline{K_m}$:** $\xi_{\mathrm{loc}}(\overline{K_2}) = 2.000000$, $\xi_{\mathrm{loc}}(\overline{K_3}) = 3.000000$.
- **Additional Family 1 closures:** $\alpha_{\mathrm{NS}}(G) = \bar\chi_f(G)$ (fails Gate 3 at `3.5`); $\vartheta_{\mathrm{NS}}(G) = \vartheta(G)$ (flat at `3.317667`); $\alpha(G) \le \alpha_q(G) \le \alpha^*(G) \le \vartheta(G)$ (lower relaxations, not upper bounds on $\Theta(G)$); orientation-invariant Hermitian/skew-symmetric perturbations satisfy $\langle M_{\mathrm{herm}}, X\rangle = \langle \operatorname{Re}(M_{\mathrm{herm}}), X\rangle$ for all real symmetric $X$ (explicit `C_5` perturbation `min_eig = -0.8229` drops to real `M5_opt`, diff `0.0`).
- **Verdict:** **REFUTED** as a sub-$\vartheta(C_7)$ upper bound: $\xi_f(\overline{C_7}) = \xi_{\mathrm{loc}}(\overline{C_7}) = 3.5 = \bar\chi_f(C_7) > \vartheta(C_7) = 3.317667$. Notably, $\xi_{\mathrm{loc}}(\overline{G})$ locks **all 9 tested graphs** (including triangle-bearing `Cbar_7`, `H_1`, `H_8`) at exact $\bar\chi_f(G)$!

---

## 2. Family 2 — Operator-Space (`cb`/Haagerup/`γ_2`), Schatten-$p$, Banach $\ell_p\to\ell_p$, $\mathcal{B}_p$, & Stable Rank

1. **Schatten-$p$ fitting functional** $\sigma_p(G) := \inf\{\|B\|_{S_p} : B_{ij} = 1\text{ if }i=j\text{ or }ij\notin E(G)\}$:
   - Satisfies $\alpha(G) \le \sigma_\infty(G) \le \sigma_p(G)$ for all $p \in [1,\infty]$ (by principal-submatrix monotonicity $\|J_k\|_{S_p} = k$).
   - **Fails Gate 1 for all $p < \infty$:** $\sigma_p(K_2) = 2^{1/p} > 1$ (`p=1: 2.0`, `p=2: 1.41421`, `p=3: 1.25992`, `p=4: 1.18921`).
   - **Fails $\boxtimes$-submultiplicativity even at $p = \infty$:** Unlike Lovász's $\min \lambda_{\max}(B) = \vartheta(G)$, minimizing $\|B\|_{\mathrm{op}}$ penalizes $|\lambda_{\min}(B)|$, creating strict gaps whenever $|\lambda_{\min}(B_{\mathrm{lov}})| > \lambda_{\max}(B_{\mathrm{lov}})$:
     - `C_5`: `lov_B` eigs `[-0.8541, 2.2361]` → `σ_∞ = 2.236068 = ϑ`.
     - `C_7`: `lov_B` eigs `[-2.2959, 3.3177]` → `σ_∞ = 3.317667 = ϑ`.
     - `H_1`: `lov_B` eigs `[-2.7246, 2.0642]` → **`σ_∞ = 2.156973 > 2.064178` (`+0.092795`)**.
     - `H_8`: `lov_B` eigs `[-3.6200, 3.3017]` → **`σ_∞ = 3.304578 > 3.301694` (`+0.002883`)**.
     - `C_5^2`: `lov_B` eigs `[-10.4508, 5.0000]` → **`σ_∞ = 7.725425 > 5.000000 = σ_∞(C_5)^2` (`+2.725425` violation)**.
2. **Banach $\ell_p \to \ell_p$ operator-norm fitting** $\beta_p(G) := \inf\{\|B\|_{p\to p} : B_{ij}=1\text{ on }i=j\text{ or }\overline{E}\}$:
   - Exact $\beta_1(G) = \beta_\infty(G) = n - \delta(G)$; **violates $\boxtimes$-submultiplicativity** on `C_5^2` (`17 > 3^2 = 9`), and $\beta_2(G) = \sigma_\infty(G)$ violates it on `C_5^2` (`7.725425 > 5`).
3. **$\boxtimes$-Submultiplicative Banach-Inverse Functional** $\mathcal{B}_p(G) := \inf\{n^{1-1/p}\|M^{-1}\mathbf{1}\|_p : M \succ 0, M_{ii}=1, M_{\overline{E}}=0\}$:
   - **Theorem (`PROVED`):** Because $(M_1\otimes M_2)^{-1}J = (M_1^{-1}J)\otimes(M_2^{-1}J)$ and $\|y\mathbf{1}^T\|_{p\to p} = n^{1-1/p}\|y\|_p$, $\mathcal{B}_p$ is **exact on $\overline{K_m}$ and $K_2$** and **$\boxtimes$-submultiplicative for ALL $p \in [1,\infty]$**.
   - **Universal lower bound:** By Hölder, $n^{1-1/p}\|y\|_p \ge \|y\|_1 \ge \mathbf{1}^T y = \mathbf{1}^T M^{-1}\mathbf{1} \ge \vartheta(G)$ for ALL $G$ and ALL $p \in [1,\infty]$, with equality on all vertex-transitive graphs.
   - **Non-VT strict separation on `H_8`:** `lov = 3.301694`, `B_1 = 3.301694`, `B_1.5 = 3.340723`, `B_2 = 3.377579`, `B_3 = 3.442966`, `B_4 = 3.496175`, **`B_inf = 3.792805` (`+0.491111 > ϑ`)**.
   - **Non-PSD collapse:** Dropping $M \succ 0$ collapses $\mathcal{B}_p^{\mathrm{nonPSD}}(C_5) \to 0$ via $M = I + c A_{C_5}$ (`c=1: 1.6667`, `c=10: 0.2381`, `c=100: 0.0249`, `c=1000: 0.0025`).
4. **Operator-space `cb`/Haagerup $\gamma_2$ & dual $\gamma_2^*$:**  
   $\gamma_2^{\mathrm{fit}}(G) = 1.000000$ on all 9 tested graphs (since $J_n = \mathbf{1}\mathbf{1}^T \implies \gamma_2(J_n) = 1 < n = \alpha(\overline{K_n})$); dual $\sqrt{\gamma_2^*(B)} \ge \sqrt{\langle B, I_n\rangle/\gamma_2(I_n)} = \sqrt{n} > 1 = \alpha(K_n)$.
5. **Stable Schatten-$p$ rank (isolating Haemers $p = 0$):**  
   For $\mathcal{S}_p(G) := \inf\{\|M\|_{S_p}^p / \|M\|_{\mathrm{op}}^p : M_{ii}=1, M_{\overline{E}}=0\}$, taking $G = K_n \sqcup K_1$ ($\alpha=2$) and $M = J_n \oplus [1]$ gives $\mathcal{S}_p(M) = 1 + n^{-p} < 2$ for **every $p > 0$** (`p=0.1, n=50: 1.6762`; `p=1, n=10: 1.1000`). Only $p = 0$ (Haemers rank) resists block-swamping.

### 2.1 Full 14-Graph Screen (`σ_p`, `β_1`, `B_p`)

| Graph | $n$ | $\vartheta$ | `σ_1` | `σ_2` | `σ_3` | `σ_4` | `σ_∞` | `β_1=β_∞` | `B_1` | `B_2` | `B_∞` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K_2` | `2` | `1.000000` | `2.00000` | `1.41421` | `1.25992` | `1.18921` | `1.000000` | `1` | `1.000000` | `1.000000` | `1.000000` |
| `P_6` | `6` | `3.000000` | `6.00000` | `5.09902` | `4.31755` | `3.94736` | `3.000000` | `5` | `3.000000` | `3.000002` | `3.000107` |
| `C_5` | `5` | `2.236068` | `5.00000` | `3.87298` | `3.20809` | `2.92326` | `2.236068` | `3` | `2.236068` | `2.236068` | `2.236068` |
| `C_7` | `7` | `3.317667` | `7.00000` | `5.91608` | `4.89028` | `4.41181` | `3.317667` | `5` | `3.317667` | `3.317667` | `3.317676` |
| `Cbar_7` | `7` | `2.109916` | `7.00000` | `4.58258` | `3.58611` | `3.14535` | `2.109916` | `3` | `2.109916` | `2.109916` | `2.109916` |
| `C_5^2` | `25` | `5.000000` | `25.00000` | `20.61553` | `15.11505` | `12.70987` | **`7.725425`** | **`17`** | `5.000000` | `5.000000` | `5.001105` |
| `C_7^2` | `49` | `11.006916` | — | `44.82187` | — | — | **`19.647476`** | `41` | — | — | — |
| `C_7⊠Cbar_7` | `49` | `7.000000` | — | `41.41256` | — | — | **`19.647474`** | `35` | — | — | — |
| `H_1` | `9` | `2.064178` | `9.00000` | `5.19615` | `3.92996` | `3.39512` | **`2.156973`** | `3` | `2.064178` | `2.064178` | `2.064206` |
| `Hbar_1` | `9` | `4.360090` | `9.00000` | `7.93725` | `6.59116` | `5.91636` | `4.360090` | `7` | `4.360090` | `4.360090` | `4.360093` |
| `H_8` | `8` | `3.301694` | `8.00000` | `6.32456` | `5.14331` | `4.60395` | **`3.304578`** | `6` | `3.301694` | **`3.377579`** | **`3.792805`** |
| `K_1` | `81` | `9.000000` | — | `70.29225` | — | — | `9.000000` | `61` | — | — | — |
| `G_27` | `27` | `9.000000` | `27.00000` | `21.42429` | `16.26078` | `14.07174` | `9.000000` | `17` | `9.000000` | `9.000000` | `9.000106` |
| `C_13` | `13` | `6.404169` | `13.00000` | `11.95826` | `10.05306` | `8.98409` | `6.404169` | `11` | `6.404169` | `6.404169` | `6.404181` |

---

## 3. Family 3 — Exact Minimal-Poset Vrana Asymptotic-Spectrum Axiom Analysis

On `S = {K_2, P_6, C_5, C_7, C̄_7, H_1, H̄_1, K_1, H_8}`, exact backtracking with **zero time limits** decides all `9 × 9 = 81` ordered pairs (`YES = 45` including diagonal, `NO = 36`, `36` strict edges).

### 3.1 Exact Total 9-Element Chain (Complete Hasse Diagram)
$$\mathbf{K_2 < H_1 < \overline{C_7} < C_5 < P_6 < H_8 < C_7 < \overline{H_1} < K_1}$$

| Step | Witness map $f: V(G) \to V(H)$ (`G ≤ H`, i.e., $\overline{G} \to \overline{H}$) | Reverse Obstruction (`H ≰ G`) |
|---|---|---|
| `K_2 < H_1` | `[0, 0]` | $\alpha(H_1)=2 > \alpha(K_2)=1$ |
| `H_1 < C̄_7` | `[0, 1, 0, 1, 2, 3, 4, 5, 6]` ($C_9 \to C_7$) | $\mathrm{odd\_girth}(\overline{C_7})=7 < 9$ |
| `C̄_7 < C_5` | `[0, 2, 0, 2, 4, 1, 3]` ($C_7 \to C_5$) | $\mathrm{odd\_girth}(C_5)=5 < 7$ |
| `C_5 < P_6` | `[0, 2, 2, 4, 0]` ($\bar\chi(C_5)=3$, $P_6 \equiv \overline{K_3}$) | $\alpha(P_6)=3 > \alpha(C_5)=2$ |
| `P_6 < H_8` | `[0, 0, 7, 7, 1, 1]` ($\alpha(H_8)=3$) | $\bar\chi_f(H_8)=3.5 > \bar\chi_f(P_6)=3.0$ |
| **`H_8 < C_7`** | `[0, 4, 6, 3, 1, 5, 5, 2]` | **exhaustive backtracking (`245` nodes, `0` hits)** |
| `C_7 < H̄_1` | `[0, 0, 2, 2, 4, 4, 6]` ($\bar\chi(C_7)=4=\alpha(C_9)$) | $\alpha(\overline{H_1})=4 > \alpha(C_7)=3$ |
| `H̄_1 < K_1` | `[0, 0, 2, 2, 4, 4, 6, 6, 9]` ($\bar\chi(C_9)=5 \le 9$) | $\alpha(K_1)=9 > \alpha(\overline{H_1})=4$ |

*(Auxiliary check: $\overline{H_8}$ has $\alpha=\vartheta=\bar\chi_f=3$, giving **$\overline{H_8} \equiv P_6 \equiv \overline{K_3}$**.)*

### 3.2 Exact Strong-Product Independence Numbers & Non-Trivial Spectrum Constraints
All 20 pairs were solved to exact optimality by `HiGHS` MILP (zero time limits; `K_1` exact by diagonal theorem). The **13 non-trivial** ($\alpha(G\boxtimes H) > \alpha(G)\alpha(H)$) inequalities are:
- Squares: `C_5^2 ≥ 5` ($\phi(C_5) \ge \sqrt{5} = 2.236068$), `C_7^2 ≥ 10`, **`H_8^2 ≥ 10`** ($\phi(H_8) \ge \sqrt{10} = 3.162278$), **`H̄_1^2 ≥ 18`** ($\phi(\overline{H_1}) \ge 3\sqrt{2} = 4.242641$).
- Complementary pairs: `C_7 ⊠ C̄_7 ≥ 7` ($\phi(C_7)\phi(\overline{C_7}) \ge 7$), `H_1 ⊠ H̄_1 = K_1 ≥ 9` ($\phi(H_1)\phi(\overline{H_1}) = \phi(K_1) \ge 9$).
- Cross pairs: `C_5 ⊠ C_7 ≥ 7`, `C_5 ⊠ H_8 ≥ 7`, `C_7 ⊠ H_8 ≥ 10`, `H̄_1 ⊠ C_7 ≥ 13`, `H̄_1 ⊠ H_8 ≥ 13`, `H̄_1 ⊠ C_5 ≥ 9`, `H̄_1 ⊠ C̄_7 ≥ 9`.
- **Disjoint-union additivity:** All 2-part partitions $G \le G_1 \sqcup G_2$ and 9 induced disjoint-union lower bounds (`C_5⊔K̄_1 ≤ H̄_1`, `C̄_7⊔K̄_1 ≤ H̄_1`, `P_6⊔K̄_1 ≤ H̄_1`, `K_2⊔K̄_1 ≤ C_5, C_7, C̄_7, H_1, H_8, H̄_1`) are recorded in `results.json`; none strictly tightens the upper envelope beyond $\bar\chi_f(G)$ on this 9-graph base set.

### 3.3 Exact Contracting Spectral-Point Envelope vs. Known Spectral Points

| Fixed $\phi(C_7)$ | $\phi(\overline{C_7})$ range | $\phi(C_5)$ range | $\phi(H_1)$ range | $\phi(\overline{H_1})$ range | $\phi(K_1)$ range | $\phi(H_8)$ range |
|---:|---|---|---|---|---|---|
| `3.258841` ($\Theta_{\mathrm{LB}}$) | **`[2.148003, 2.333333]`** | `[2.236068, 2.500000]` | `[2.000000, 2.250000]` | `[4.242641, 4.500000]` | `[9.000000, 10.125000]` | **`[3.162278, 3.258841]`** |
| `3.270000` | **`[2.140673, 2.333333]`** | `[2.236068, 2.500000]` | `[2.000000, 2.250000]` | `[4.242641, 4.500000]` | `[9.000000, 10.125000]` | **`[3.162278, 3.270000]`** |
| `3.290000` | **`[2.127660, 2.333333]`** | `[2.236068, 2.500000]` | `[2.000000, 2.250000]` | `[4.242641, 4.500000]` | `[9.000000, 10.125000]` | **`[3.162278, 3.290000]`** |
| `3.300000` | **`[2.121212, 2.333333]`** | `[2.236068, 2.500000]` | `[2.000000, 2.250000]` | `[4.242641, 4.500000]` | `[9.000000, 10.125000]` | **`[3.162278, 3.300000]`** |
| `3.310000` | `[2.114804, 2.333333]` | `[2.236068, 2.500000]` | `[2.000000, 2.250000]` | `[4.242641, 4.500000]` | `[9.000000, 10.125000]` | `[3.162278, 3.310000]` |
| `3.317667` ($\vartheta$) | `[2.109916, 2.333333]` | `[2.236068, 2.500000]` | `[2.000000, 2.250000]` | `[4.242641, 4.500000]` | `[9.000000, 10.125000]` | `[3.162278, 3.317667]` |

**Exact mathematical signature of any contracting $\phi \in \Delta(\mathcal{G})$ with $\phi(C_7) < \vartheta(C_7)$ vs. flat points ($\vartheta, \mathcal{H}_f^{\mathbb{F}}, \bar\chi_f, \xi_f$):**
1. **Simultaneous anti-correlation on $(C_7, \overline{C_7})$:** $\phi(\overline{C_7}) \ge 7/\phi(C_7) > \vartheta(\overline{C_7}) = 2.109916$ (up to $\ge 2.148003$ at $\Theta_{\mathrm{LB}}$), remaining strictly inside the W32.3 window $(\vartheta(\overline{C_7}), \sqrt{5}]$.
2. **Co-contraction of $H_8$:** Because $H_8 < C_7$ strictly, whenever $\phi(C_7) < \vartheta(H_8) = 3.301694$, **$\phi(H_8)$ must also contract strictly below $\vartheta(H_8)$** (while staying $\ge \sqrt{10} = 3.162278$).
3. **Second independent complement-sacrifice pair $(H_1, \overline{H_1})$:** Since $\phi(H_1)\phi(\overline{H_1}) = \phi(K_1) \ge 9$, any contraction of $\overline{H_1}$ below $\vartheta(\overline{H_1}) = 4.360090$ forces $\phi(H_1) > \vartheta(H_1) = 2.064178$ (and at $\phi(\overline{H_1}) = 3\sqrt{2} = 4.242641$, forces $\phi(H_1) \ge 3/\sqrt{2} = 2.121320 > \vartheta(\overline{C_7})$, pushing $\phi(\overline{C_7})$ above $\vartheta(\overline{C_7})$ *even without* using $C_7 \boxtimes \overline{C_7}$!).
4. **Comparison to known spectral points:** $\vartheta$ is flat on the entire chain (`C_7=3.317667, Cbar_7=2.109916, H_1=2.064178, Hbar_1=4.360090, H_8=3.301694, K_1=9.0`); $\bar\chi_f$ and $\xi_f(\overline{\cdot})$ saturate the upper ceiling (`C_7=3.5, Cbar_7=7/3, H_1=9/4, Hbar_1=9/2, K_1=10.125, H_8=3.5`); $\mathcal{H}_f^{\mathbb{F}}$ matches $\bar\chi_f$ on `C_5=2.5, Cbar_7=7/3, H_1=9/4` (Chunk 11 Thm A2) and is forced $\ge 3\sqrt{2} = 4.242641$ on $\overline{H_1}$ and $\ge \sqrt{10}$ on $H_8$, leaving $\mathcal{H}_f^{\mathbb{F}}(C_7) \in [3.258841, 3.5]$ open (and compatible with every axiom on this 9-element poset).
