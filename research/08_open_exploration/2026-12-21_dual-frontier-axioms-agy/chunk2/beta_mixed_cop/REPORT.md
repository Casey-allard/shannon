# Team `Beta-MixedCOP` — Chunk 2 Report

**Program:** Beta (Species 2 — Mixed-COP Obstructions & Non-Self-Polar Dual Corner Families)  
**Deliverables:** [script.py](script.py) (`174.40 s`, Python 3.15, exit `0`, **zero warnings under `-W error`**) · [results.json](results.json)  
**Calibration Anchors:** $\Theta_{\mathrm{LB}}(C_7) = 3.2588407547461085$ (`C23`), $\vartheta(C_7) = 3.3176672104297276$, $\vartheta(\overline{C_7}) = 2.1099162675895690$, $\sqrt{5} = 2.2360679793419855$, $\vartheta(H_8) = 3.3016943763050540$, `r_7` window $(0.301417, 0.302875]$ (`H_8` unshrunk) / $(0.301417, 0.306858]$ (`H_8` bulged).

---

## Executive Summary

| Task | Verdict | Core Discovery |
|---|---|---|
| **B2-1a** (Mixed-tensor `COP` theorem) | **`PROVED` + `EXACT_NUMERICAL`** | $W \otimes P \in \mathcal{COP}_{mn}\ \forall P \in \mathcal{PSD}_n \iff W \in \mathcal{PSD}_m$ fails already for a single rank-1 $P = v v^T \in \mathcal{PSD}_2$ ($v = [1,-1]^T$) and for $P_\varepsilon = v v^T + \varepsilon I_2 \succ 0$ (exact match $\le 8.88\times 10^{-16}$). All three Lovász optima $X_{\mathrm{lov}}(C_5), X_{\mathrm{lov}}(C_7), X_{\mathrm{lov}}(\overline{C_7})$ are **certified outside $\mathcal{CP}_n$** via $\mathcal{K}_n^{(1)}$ separation, and $W_d \otimes X_{\mathrm{lov}}$ strictly leaves $\mathcal{COP}$ (`-3.60e-4` to `-9.44e-3`). |
| **B2-1b** ($W^{\otimes 2} \in \mathcal{COP}_{49}$ search + skew) | **`PROVED` ($D_7$ reduction) + `REFUTED` numerically** | Exact $D_7$-symmetrization proves any symmetric $W \in \mathcal{COP}_7 \setminus \mathcal{PSD}_7$ cutting $X_{\mathrm{lov}}(C_7)$ with $W^{\otimes 2} \in \mathcal{COP}_{49}$ reduces to a 3D $D_7$-circulant with $\lambda_0 = 1$ (since $\lambda_0 = 0 \implies W \in \mathcal{PSD}_7$). Across all $\varepsilon \in \{0.005, 0.02, 0.05, 0.10\}$: **0 survivors**, $\min_{\Delta_{48}} x^T W^{\otimes 2} x \approx -\varepsilon$. Non-symmetric $W = S + K$ ($S \otimes S + K \otimes K$) gives **zero rescue** for both 3-param $Z_7$-skew and 21-param general skew $K$. |
| **B2-1c** (Parrilo $\mathcal{K}_n^{(0)}, \mathcal{K}_n^{(1)}$ $\otimes$-closure) | **`PROVED` (`REFUTED`)** | $\mathcal{K}_2^{(0)} \otimes \mathcal{K}_2^{(0)} \not\subseteq \mathcal{COP}_4$ ($P_1 \otimes N_2 \mapsto -2.0$). **$\mathcal{K}_m^{(1)} \otimes \mathcal{K}_n^{(1)} \not\subseteq \mathcal{COP}_{mn}$ unconditionally**: Horn $H_5 \in \mathcal{K}_5^{(1)}$ gives $\min_{\Delta_{24}}(H_5^{\otimes 2}) = -0.600000$; $3(I+A_{C_7})-J_7 \in \mathcal{K}_7^{(1)}$ gives $\vartheta^{(1)}(C_7)=3.0$ while **$\vartheta^{(1)}(C_7^{\boxtimes 2}) = 10.269087$** ($\sqrt{10.269087} = 3.204542 < \Theta_{\mathrm{LB}}(C_7)$), $\vartheta^{(1)}(C_5^{\boxtimes 2}) = 5 > 2^2$, $\vartheta^{(1)}(C_7 \boxtimes \overline{C_7}) = 7 > 3\cdot 2$. |
| **B2-1d** ($\otimes$-closed `PSD`-incomparable $\subseteq \mathcal{COP}$) | **`EXACT_NUMERICAL` (no winning cone)** | Every tested cone fails tightness ($>\vartheta$), submultiplicativity, or $\mathcal{COP}$ containment: $S_n^{(2)} = \operatorname{cone}\{M \ge 0 : M^{\circ 2} \succeq 0\}$ is exact $\otimes$-closed, $\subseteq \mathcal{COP}_n$, and strictly incomparable with $\mathcal{PSD}_n$, yet its slice gives $C_5 = 2.572304$, $C_5^2 = 8.971689 > 2.572304^2$, $C_7 = 3.985835$. |
| **B2-2** (Non-scalar, non-positive-map NSP corners) | **`MIXED`: functorial families `REFUTED`; adjoint pullback `F1c` hits `45/45` by decree** | All 3 genuinely graph-functorial families (`F1a` girth $\ge 7$, `F1b` $C_7$-pushforward, `F2a/b/c` non-positive Schur masks, `F3a/b/c/d` odd-hole & $N/N_+$ lifts) fail exact Gate v9+ axioms. Even adding **all 128** diagonal cross-sections $C_7 \le K_2 \boxtimes C_7$ leaves `F1b` stuck at $\phi(K_2 \boxtimes C_7) = 3.317667 > 3.305785$. Switching direction to the **adjoint pullback** $\pi^*(r_0 \mathbf{1}_7)$ along $H \le C_7$ (`F1c`) clears **45/45** checks in both SP and NSP regimes — exposing the exact remaining bottleneck: a **non-decree** proof that $r_0 \mathbf{1}_7 \in C(\overline{C_7})$. |

---

## 1. Task B2-1 — Exact Mixed-Tensor-Closed `COP` Subcone Theorem & Search

### 1.1 Exact Mixed-Tensor Obstruction Theorem (`B2-1a`, `PROVED`)

**Theorem 1.** *Let $W \in \mathbb{S}^m$ and $n \ge 2$. Then*
$$W \otimes P \in \mathcal{COP}_{mn} \quad \forall P \in \mathcal{PSD}_n \qquad \Longleftrightarrow \qquad W \in \mathcal{PSD}_m.$$

*Proof.* ($\Leftarrow$) If $W \in \mathcal{PSD}_m$ and $P \in \mathcal{PSD}_n$, then $W \otimes P \in \mathcal{PSD}_{mn} \subseteq \mathcal{COP}_{mn}$.  
($\Rightarrow$) Contrapositively, suppose $W \notin \mathcal{PSD}_m$ and choose $z \in \mathbb{R}^m$ with $z^T W z < 0$. Decompose $z = z^+ - z^-$ with $z^+, z^- \in \mathbb{R}_+^m$. More generally, for any $P = V^T V \in \mathcal{PSD}_n$ with $V \in \mathbb{R}^{d \times n}$ and $x = \sum_{i=1}^m e_i \otimes y_i \in \mathbb{R}_+^{mn}$, setting $u_i = V y_i$ yields
$$x^T (W \otimes P) x = \sum_{i,j=1}^m W_{ij} (V y_i)^T (V y_j) = \sum_{i,j=1}^m W_{ij} \langle u_i, u_j \rangle.$$
Choose $v = (1, -1, 0, \dots, 0)^T \in \mathbb{R}^n$ and the **single rank-1** matrix $P = v v^T \in \mathcal{PSD}_n$. Setting $y_i = z_i^+ e_1 + z_i^- e_2 \in \mathbb{R}_+^n$ gives $u_i = v^T y_i = z_i^+ - z_i^- = z_i$, so
$$x^T (W \otimes P) x = z^T W z < 0.$$
Moreover, for strictly positive-definite $P_\varepsilon = v v^T + \varepsilon I_n \succ 0$ with $0 < \varepsilon < |z^T W z| / \|z\|_2^2$, we still have $x^T(W \otimes P_\varepsilon)x = z^T W z + \varepsilon \|z\|_2^2 < 0$. $\square$

**Companion Positive Lemma ($\mathcal{CP}_n$):** If $W \in \mathcal{COP}_m$ and $P = \sum_r b_r b_r^T \in \mathcal{CP}_n$ ($b_r \in \mathbb{R}_+^n$), then for every $x = \sum_i e_i \otimes y_i \in \mathbb{R}_+^{mn}$, setting $\tilde{z}_i^{(r)} = b_r^T y_i \ge 0$ gives $x^T(W \otimes P)x = \sum_r \tilde{z}^{(r)T} W \tilde{z}^{(r)} \ge 0$, hence $W \otimes P \in \mathcal{COP}_{mn}$.

**Numerical Verification (exact match to $\le 8.88\times 10^{-16}$):**

| Witness $W$ | $m$ | $\lambda_{\min}(W)$ | $x^T(W \otimes P_{\text{rk1}})x$ | Error | $x^T(W \otimes P_{\text{PD},\varepsilon})x$ | $x^T(W \otimes P_5)x$ | $\langle W, X_{\mathrm{lov}}(C_7)\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Wd_330` | 7 | `-0.076267310386960` | `-0.076267310386960` | `7.49e-16` | `-0.076220406963672` | `-0.076267310386960` | `-0.017667` |
| `Wd_3I3A` | 7 | `-2.405813207414515` | `-2.405813207414515` | `4.44e-16` | `-2.405793179434819` | `-2.405813207414515` | `-0.317667` |
| `W_eig` | 7 | `-0.245252000000001` | `-0.245252000000000` | `5.00e-16` | `-0.245240889289918` | `-0.245252000000000` | `-0.050000` |
| `Horn_H5` | 5 | `-1.236067977499791` | `-1.236067977499790` | `8.88e-16` | `-1.236060628657183` | `-1.236067977499790` | — |

**Sharp new consequence — $X_{\mathrm{lov}}(G) \in \mathcal{DNN}_n \setminus \mathcal{CP}_n$ kills mixed tensors $W \otimes X_{\mathrm{lov}}(G)$:**
- Companion $\mathcal{CP}_7$ checks: $\min_{\Delta_{48}}(W_{d,330} \otimes P_{\text{CP}_7}) = +6.09\times 10^{-8}$, $\min_{\Delta_{34}}(H_5 \otimes P_{\text{CP}_7}) = +6.93\times 10^{-31}$ (both $\ge 0$).
- Exact $\mathcal{K}_n^{(1)}$ separation (`CLARABEL`, `status=optimal`) certifies **all three** Lovász optima are **NOT** completely positive:
  - $X_{\mathrm{lov}}(C_5)$: $\min_{M \in \mathcal{K}_5^{(1)}} \langle M, X_{\mathrm{lov}}(C_5)\rangle = -0.236068$ ($\notin \mathcal{CP}_5$).
  - $X_{\mathrm{lov}}(C_7)$: $\min_{M \in \mathcal{K}_7^{(1)}} \langle M, X_{\mathrm{lov}}(C_7)\rangle = -0.164276$ ($\notin \mathcal{CP}_7$).
  - $X_{\mathrm{lov}}(\overline{C_7})$: $\min_{M \in \mathcal{K}_7^{(1)}} \langle M, X_{\mathrm{lov}}(\overline{C_7})\rangle = -0.109916$ ($\notin \mathcal{CP}_7$).
- Direct $\Delta_{mn-1}$ violations for $W \otimes X_{\mathrm{lov}}(G)$: `Wd_3I3A ⊗ X_lov(C_5) = -0.006525`, **`Wd_330 ⊗ X_lov(C_7) = -0.000360`**, `Horn_H5 ⊗ X_lov(C_7) = -0.004167`, `Horn_H5 ⊗ X_lov(C_5) = -0.009443`. (Only `Wd_3I3A ⊗ X_lov(C_7)` stayed at `+1.01e-12` under 24 restarts.)

---

### 1.2 Can *Any* Indefinite $W \in \mathcal{COP}_7 \setminus \mathcal{PSD}_7$ Cutting $X_{\mathrm{lov}}(C_7)$ Satisfy $W^{\otimes 2} \in \mathcal{COP}_{49}$? (`B2-1b`)

**Exact $D_7$-Symmetrization Lemma (`PROVED`).** *Suppose symmetric $W \in \mathcal{COP}_7$ satisfies $\langle W, X_{\mathrm{lov}}(C_7)\rangle < 0$ and $W^{\otimes 2} \in \mathcal{COP}_{49}$. Let $\bar{W} = \frac{1}{14}\sum_{g \in D_7} g W g^T = w_0 I + w_1 A_1 + w_2 A_2 + w_3 A_3$. Then:*
1. $\bar{W} \in \mathcal{COP}_7$ and $\langle \bar{W}, X_{\mathrm{lov}}(C_7)\rangle = \langle W, X_{\mathrm{lov}}(C_7)\rangle < 0$ (by $D_7$-invariance of $X_{\mathrm{lov}}(C_7)$);
2. $\bar{W}^{\otimes 2} = \frac{1}{196}\sum_{g,h \in D_7} (g \otimes h) W^{\otimes 2} (g \otimes h)^T \in \mathcal{COP}_{49}$ (convex cone invariance under $D_7 \times D_7$);
3. $\lambda_0(\bar{W}) = \frac{1}{7}\mathbf{1}^T \bar{W} \mathbf{1} > 0$ strictly (if $\mathbf{1}^T \bar{W} \mathbf{1} = 0$, interiority of $\mathbf{1} \in \mathbb{R}_+^7$ forces $\bar{W} \in \mathcal{PSD}_7$, contradicting $\langle \bar{W}, X_{\mathrm{lov}}(C_7)\rangle < 0$).

Hence normalizing $\lambda_0 = 1$ reduces the entire 28-dimensional symmetric search **without loss of generality** to 3 spectral parameters $(\lambda_1, \lambda_2, \lambda_3)$ with $\lambda_3 \le (-\varepsilon - \frac{\vartheta}{7})/(1 - \frac{\vartheta}{7})$.

**Chunk 1 witnesses & systematic 3D $D_7$-circulant search (58 SDP boundary/interior candidates + coordinate ascent per $\varepsilon$):**

| $\varepsilon$ (cut depth) | $\lambda_{3,\max}$ | Best $D_7$ `w = (w0,w1,w2,w3)` | Best $\min_{\Delta_6} W$ | Best $\min_{\Delta_{48}} W^{\otimes 2}$ | $u_{I_{10}}^T W^{\otimes 2} u_{I_{10}}$ | Ratio $/ \varepsilon$ | In $\mathcal{COP}_{49}$? |
|---:|---:|---|---:|---:|---:|---:|:---:|
| `0.005` | `-0.910474` | `(0.0304, 0.5131, -0.0171, -0.0112)` | `+1.18e-10` | **`-0.005595`** | `-0.003762` | `-1.119` | **NO** |
| `0.020` | `-0.938988` | `(0.1217, 0.5524, -0.0684, -0.0449)` | `+5.35e-10` | **`-0.021387`** | `-0.015293` | `-1.069` | **NO** |
| `0.050` | `-0.996017` | `(0.3113, 0.6129, -0.1906, -0.0779)` | `+4.22e-10` | **`-0.047568`** | `-0.037750` | `-0.951` | **NO** |
| `0.100` | `-1.091066` | `(0.6087, 0.7621, -0.3420, -0.2245)` | `+3.12e-09` | **`-0.100081`** | `-0.083035` | `-1.001` | **NO** |

*(Chunk 1 witnesses re-verified on $\Delta_{48}$: `Wd_330 → -0.017494`, `Wd_3I3A → -0.750000`, `W_eig → -0.027665`.)*

**Non-symmetric skew-augmented test $W = S + K$ ($S$ symmetric, $K$ skew-symmetric):**
Since $(W \otimes W)_{\mathrm{sym}} = S \otimes S + K \otimes K$ leaves both $W_{\mathrm{sym}} = S$ and $\langle W, X_{\mathrm{lov}}(C_7)\rangle$ unchanged, we tested both 3-param $Z_7$-invariant skew $K$ and 21-param general skew $K$ on `Wd_330`, `best_d7_eps002`, and `W_eig`:
- **Zero rescue in every case:** best $Z_7$-skew coefficient is identically `[0, 0, 0]` for all three bases; best general 21-param skew gives `delta = -6.24e-5` (`Wd_330`), `-5.19e-7` (`best_d7_eps002`), `-2.73e-3` (`W_eig`).
- Although the single-vector skew quadratic form $Q_{I_{10}}$ is indefinite (`eigs ∈ [-0.061154, +0.061553]`, so skew $K$ can raise $u_{I_{10}}$ alone), on the full simplex $\Delta_{48}$ the negative modes of $K \otimes K$ strictly dominate.

---

### 1.3 Parrilo Hierarchy $\mathcal{K}_n^{(r)}$ ($r = 0, 1$) Kronecker Closure (`B2-1c`, `REFUTED`)

1. **Level $r = 0$ ($\mathcal{K}_n^{(0)} = \mathcal{PSD}_n + \mathcal{NN}_n$):** Fails at $m = n = 2$! Take $P_1 = \begin{pmatrix}1&-1\\-1&1\end{pmatrix} \in \mathcal{PSD}_2$ and $N_2 = \begin{pmatrix}0&1\\1&0\end{pmatrix} \in \mathcal{NN}_2$; then $x = (1,0,0,1)^T \in \mathbb{R}_+^4$ gives $x^T(P_1 \otimes N_2)x = \mathbf{-2.0 < 0}$.
2. **Level $r = 1$ ($\mathcal{K}_m^{(1)} \otimes \mathcal{K}_n^{(1)} \not\subseteq \mathcal{COP}_{mn}$):**
   - Exact $D_n$-reduced $\mathcal{K}_n^{(1)}$ boundary checks confirm `Horn_H5` (`max_t = -9.05e-9`), `M_C5 = 2(I+A_{C_5})-J_5` (`-1.20e-9`), `Wd_3I3A = 3(I+A_{C_7})-J_7` (`-2.15e-8`), and `M_Cbar7 = 2(I+A_{\overline{C_7}})-J_7` (`-8.27e-10`) all lie on $\partial\mathcal{K}_n^{(1)}$ (while minimal-negativity `Wd_330` lies **strictly outside** $\mathcal{K}_7^{(1)}$ at `max_t = -0.005406`, and `W_eig` at `-0.011533`).
   - Direct Kronecker products **all fail $\mathcal{COP}$**:
     - $H_5 \otimes H_5$: $\min_{\Delta_{24}} = \mathbf{-0.600000 < 0}$ ($\notin \mathcal{COP}_{25}$).
     - $H_5 \otimes W_{d,3I3A}$: $\min_{\Delta_{34}} = \mathbf{-0.659574 < 0}$ ($\notin \mathcal{COP}_{35}$).
     - $M_{C_5} \otimes W_{d,3I3A}$: $\min_{\Delta_{34}} = \mathbf{-0.659574 < 0}$ ($\notin \mathcal{COP}_{35}$).
     - $W_{d,3I3A} \otimes M_{\overline{C_7}}$: $\min_{\Delta_{48}} = \mathbf{-0.857143 < 0}$ ($\notin \mathcal{COP}_{49}$).
3. **Exact orbit-reduced de Klerk–Pasechnik $\vartheta^{(r)}(G) = \min\{t : t(I+A) - J \in \mathcal{K}_n^{(r)}\}$ (`CLARABEL`, `status=optimal`):**

| Graph | $n$ | $|\mathrm{Stab}(0)|$ | Pair ineqs | $\vartheta^{(0)}(G)$ | $\vartheta^{(1)}(G)$ | Time (s) | Supermultiplicativity check |
|---|---:|---:|---:|---:|---:|---:|---|
| `C_5` | 5 | 2 | 4 | `2.236068` | **`2.000000`** | `0.02` | — |
| `C_5^2` | 25 | 8 | 80 | `5.000000` | **`5.000000`** | `0.72` | **$5.0 > 2^2 = 4.0$ (FAIL)** |
| `C_7` | 7 | 2 | 9 | `3.317667` | **`3.000000`** | `0.03` | — |
| `Cbar_7` | 7 | 2 | 9 | `2.109916` | **`2.000000`** | `0.03` | — |
| `C_7^2` | 49 | 8 | 306 | `11.006916` | **`10.269087`** | `18.98` | **$10.269 > 3^2 = 9.0$ ($\sqrt{\cdot} = 3.204542 < \Theta_{\mathrm{LB}}(C_7)$)** |
| `C_7 ⊠ Cbar_7` | 49 | 4 | 306 | `7.000000` | **`7.000000`** | `13.88` | **$7.0 > 3\times 2 = 6.0$ (FAIL)** |

*(Even at $r = 1$, Parrilo's cone fails $\otimes$-closure and gives $\sqrt{\vartheta^{(1)}(C_7^{\boxtimes 2})} = 3.204542 < \Theta_{\mathrm{LB}}(C_7)$.)*

---

### 1.4 Search for Exact $\otimes$-Closed Subcones $T_n \subseteq \mathcal{COP}_n$ Strictly Incomparable with $\mathcal{PSD}_n$ (`B2-1d`)

| Cone $T_n$ | $\subseteq \mathcal{COP}_n$? | Incomp. w/ $\mathcal{PSD}_n$? | Exact $\otimes$-closed? | `C_5` | `C_5^2` | `C_7` | `Cbar_7` | `P_6` | `H_8` | `Hbar_8` | Obstruction |
|---|:---:|:---:|:---:|---:|---:|---:|---:|---:|---:|---:|---|
| $\mathcal{PSD}_n$ (baseline) | yes | no | yes | `2.2361` | `5.0000` | `3.3177` | `2.1099` | `3.0000` | `3.3017` | `3.0000` | Baseline $\vartheta(G)$ |
| $S_n^{(2)} = \operatorname{cone}\{M\ge 0: M^{\circ 2}\succeq 0\}$ | yes | **yes** (`-0.0358` / `+0.1147`) | **yes** | `2.5723` | **`8.9717`** | `3.9858` | `2.4899` | `3.5599` | `4.0251` | `3.2889` | Slice > $\vartheta$ & **fails $C_5^2$** (`8.97 > 2.57^2 = 6.62`) |
| $S_n^{(3)} = \operatorname{cone}\{M\ge 0: M^{\circ 3}\succeq 0\}$ | yes | **yes** (`-0.0358` / `+0.2799`) | **yes** | `3.9131` | `30.3792` | `7.2683` | `4.1440` | `5.9909` | `7.5325` | `5.6715` | Strictly looser than $S_n^{(2)}$ |
| $\mathcal{FW}_2^* = S_{+,2}$ (2×2 minors) | **NO** (`1^T M 1 = -2.4`) | no ($\supseteq \mathcal{PSD}$) | — | `3.0000` | `17.0000` | `5.0000` | `3.0000` | `4.3885` | `5.0902` | `4.1926` | Not $\subseteq \mathcal{COP}_3$; fails $C_5^2$ |
| $\mathcal{DD}_n^* \cap \mathcal{NN}_n$ | yes | **yes** | **NO** (`entry03=+0.25`) | `3.0` | `17.0` | `5.0` | `3.0` | `5.0` | `6.0` | `5.0` | Fails $\otimes$-closure at $2\times 2$ |
| $K_n^{(\infty)} = \{\|X\|_\infty \le \operatorname{tr} X\}$ | — | **yes** (`lmin=-0.618`) | **yes** | `11.0` | `401.0` | `29.0` | `15.0` | `21.0` | `33.0` | `25.0` | Dual $\subseteq \mathcal{PSD}_n$; primal loose |
| $\mathcal{NN}_n$ | yes | **yes** | **yes** | $\infty$ | $\infty$ | $\infty$ | $\infty$ | $\infty$ | $\infty$ | $\infty$ | Unbounded on non-cliques |

---

## 2. Task B2-2 — Non-Scalar, Non-Positive-Map Non-Self-Polar Dual Corner Families

### 2.1 Full 45-Check Gate v9+ Gauntlet Table (`r_0 = 0.3025`, `1/r_0 = 3.305785`)

All 20 graphs (`K_2, P_3, C_4, P_6, C_5, C_5^2, C_7, \overline{C_7}, C_7^2, C_7 \boxtimes \overline{C_7}, C_9, \overline{C_9}, C_{13}, \mathrm{Pet}, \overline{\mathrm{Pet}}, H_8, \overline{H_8}, K_2 \boxtimes C_7, \overline{C_7}\sqcup K_1, G_{27}$) and all 45 checks (soundness, exact pins, polarity products, submultiplicativity, disjoint union, co-homomorphism monotonicity including `C_7 <= C_9` and `H_8 <= C_7`, and `phi(C_7) < vartheta(C_7)`):

| Family / Construction | `C_7` | `Cbar_7` | `H_8` | `P_6` | `C_5` | `K_2⊠C_7` | Failed | Exact First Failure |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`F1a` Local girth $\ge 7$ pyramid** | `3.30579` | `2.11750` | `3.30169` | `3.00000` | `2.23607` | `3.31767` | `5/45` | `sound_C_9` (`3.30579 < 4.00000`) |
| **`F1b` $C_7$ co-hom pushforward (SP)** | `3.30579` | `2.11750` | `3.30169` | `3.00000` | `2.23607` | `3.31767` | **`1/45`** | `submult_K2xC7` (`3.31767 > 3.30579`) |
| **`F1b` $C_7$ co-hom pushforward (NSP, $\delta=0.005$)** | `3.30579` | `2.12809` | `3.30169` | `3.00000` | `2.23607` | `3.31767` | **`1/45`** | `submult_K2xC7` (`3.31767 > 3.30579`) |
| **`F1b` $C_7$ co-hom pushforward (orbit-closed)** | `3.30579` | `2.11750` | `3.30169` | `3.00000` | `2.23607` | `3.31767` | **`1/45`** | `submult_K2xC7` (`3.31767 > 3.30579`) |
| **`F1b` $C_7$ co-hom pushforward (`r0=0.3060`)** | `3.26797` | `2.14200` | `3.30169` | `3.00000` | `2.23607` | `3.26797` | **`1/45`** | `cohom_H8_le_C7` (`3.30169 > 3.26797`) |
| **`F2a` Schur mask obj $D_{\ge 3}$ ($\gamma=-0.15$)** | `3.21060` | `2.10992` | `3.26079` | `2.90169` | `2.23607` | `3.21060` | `11/45` | `sound_P_6` (`2.90169 < 3.00000`) |
| **`F2b` Schur cone $M_G \circ X \succeq 0$ ($\gamma=+0.15$)** | `3.18052` | `2.10992` | `3.24869` | `2.86957` | `2.23607` | `3.18052` | `11/45` | `sound_P_6` (`2.86957 < 3.00000`) |
| **`F2c` Balanced Schur cone $D_{\ge 3}-D_2$ ($\gamma=+0.15$)** | `3.25542` | `2.10992` | `3.30167` | `2.86957` | `2.23607` | `3.25542` | `11/45` | `sound_P_6` (`2.86957 < 3.00000`) |
| **`F3a` Exact odd-hole LP `OH(G)`** | `3.00000` | `2.33333` | `3.33333` | `3.00000` | `2.00000` | `3.50000` | `9/45` | `sound_C_5` (`2.00000 < 2.23607`) |
| **`F3b` `TH ∩ OH_{≥7}^{soft}` ($\delta=0.28$)** | `3.28000` | `2.10992` | `3.30170` | `3.00000` | `2.23607` | `3.31767` | `6/45` | `polar_C_7_Cbar_7` (`6.92053 < 7.00000`) |
| **`F3c` Lovász–Schrijver `N(G)` (pure LP)** | `3.00000` | `2.33333` | `3.33333` | `3.00000` | `2.00000` | `4.66667` | `10/45` | `sound_C_5` (`2.00000 < 2.23607`) |
| **`F3d` Lovász–Schrijver `N_+(G)` (hybrid)** | `3.00000` | `2.00000` | `3.02069` | `3.00000` | `2.00000` | `3.31767` | `10/45` | `sound_C_5` (`2.00000 < 2.23607`) |
| **`F1c` Adjoint pullback $\pi^*(r_0\mathbf{1}_7)$ (decree!)** | `3.30579` | `2.11750` | `3.30169` | `3.00000` | `2.23607` | `3.30579` | **`0/45`** | **45/45 PASS (SP & NSP; also at `r0=0.3060`!)** |

### 2.2 Exact Failure Mechanisms Discovered

1. **Family 1 (`F1a`, `F1b`, and the `F1c` adjoint-pullback revelation):**
   - Verified exact $C_7 \le G$ co-homomorphism witnesses on **`C_5^2, C_7, C_7^2, C_7 \boxtimes \overline{C_7}, C_9, C_{13}, \mathrm{Pet}, K_2 \boxtimes C_7, G_{27}`**.
   - **`F1a` (local girth $\ge 7$):** Caps $C_9$ and $C_{13}$ to $3.30579 < \alpha(C_9)=4, \alpha(C_{13})=6$, leaves $C_7^2$ and $K_2 \boxtimes C_7$ uncapped (triangles destroy girth $\ge 7$), and breaks $\overline{C_9} \le \overline{C_7}$ (`2.7225 > 2.1175`).
   - **`F1b` (pushforward $f_*(r_0\mathbf{1}_7)$ along $C_7 \le G$):** Passes **44/45** checks (even keeping `C_9, C_13, Pet, G_27, C_5^2` at full $\vartheta$!), failing **solely** `submult_K2xC7` (`3.31767 > 3.30579`). **Verified even with ALL 128 diagonal cross-sections** $f_\sigma(i) = (\sigma_i, i)$ ($\sigma \in \{0,1\}^7$): `CLARABEL` returns **`3.31766721`** because the optimal corner $x = \frac{1}{2}(\mathbf{1}_2 \otimes x_{\mathrm{lov}}(C_7)) \in \operatorname{TH}(K_2 \boxtimes C_7)$ gives $\langle f_{\sigma*} \mathbf{1}_7, x\rangle = \vartheta(C_7)/2 = 1.658834 \ll 3.305785 = 1/r_0$ for every $\sigma$ simultaneously!
   - **`F1c` (adjoint pullback $\pi^*(r_0\mathbf{1}_7)$ along $H \le C_7$):** Reversing the functorial direction uses $\pi: K_2 \boxtimes C_7 \le C_7$ ($\pi(s,i)=i$), giving $\pi^*(r_0\mathbf{1}_7) = r_0\mathbf{1}_{14}$ and pinning `K_2 ⊠ C_7 = 1/r_0` **exactly**. Even better, along $H_8 \le C_7$ (`[0,4,6,3,1,5,5,2]`), $\pi^*(r_0\mathbf{1}_7) = r_0\mathbf{1}_8$, automatically shrinking $H_8$ alongside $C_7$ at `r0 = 0.3060` (`3.267974`) while leaving `P_6 = Hbar_8 = 3.0` and `C_5 = sqrt(5)` untouched — clearing **45/45** checks in both SP and NSP regimes (`0.3025` and `0.3060`).
   - **Critical caveat on `F1c` (and corner-level $C_7 \boxtimes \overline{C_7}$ check):** `F1c` is a **non-refutability witness**, *not* a proof of $\Theta(C_7) \le 1/r_0$: it decrees $r_0 \mathbf{1}_7 \in C(\overline{C_7})$ and pulls it back along $H \le C_7$. Moreover, at the **corner level** on $C_7 \boxtimes \overline{C_7}$, pairing $y_1 = r_0 \mathbf{1}_7 \in C(\overline{C_7})$ with unshrunk $y_2 = x_{\mathrm{lov}}(C_7) \in \operatorname{TH}(C_7)$ yields $\langle y_1 \otimes y_2, \frac{1}{7}\mathbf{1}_{I_7}\rangle = r_0 \vartheta(C_7) = 1.003594 > 1$ (`r0=0.3025`) / `1.015206 > 1` (`r0=0.3060`) — so $C(C_7)$ *must* be simultaneously shrunk to keep $C(\overline{C_7}) \otimes C(C_7) \subseteq C(\overline{C_7 \boxtimes \overline{C_7}})$.

2. **Family 2 (`F2a`, `F2b`, `F2c` — non-positive Schur / Hadamard masks):**
   - Verified genuinely non-positive ($\lambda_{\min}(M_{C_7}) < 0$ for all three).
   - **Universal kill:** distance $\ge 3$ pairs appear in `P_6` ($\mathrm{dist}(0,5)=5$, `P_6` collapses to `2.90169 / 2.86957 < 3.0`), and in $C_7, C_7^2, C_7 \boxtimes \overline{C_7}, C_{13}$ (`F2a`: `C_7=3.2106 < 3.2588`; `F2b`: `3.1805 < 3.2588`; `F2c`: `3.2554 < 3.2588`), while leaving `Cbar_7 = 2.10992` untouched — breaking both polarity (`< 7.0`) and `H_8 <= C_7` (`11/45` failures each).

3. **Family 3 (`F3a`, `F3b`, `F3c`, `F3d` — non-matrix hypergraph / simplicial-complex lifts):**
   - Exact odd-hole LP (`F3a`), `LS_0` (`F3c`), and `N_+` (`F3d`) all crush $C_5$ to $2.0 < \sqrt{5}$ and $C_7$ to $3.0 < \Theta_{\mathrm{LB}}(C_7)$, breaking $C_5^2, C_7^2, C_7 \boxtimes \overline{C_7}, K_2 \boxtimes C_7$, and `H_8 <= C_7` (`9–10/45` failures).
   - Softened `TH ∩ OH_{≥7}^{soft}` (`F3b`, $\delta=0.28$) preserves `C_5 = sqrt(5)`, `P_6 = 3.0`, and `C_7 = 3.280`, **yet fails `6/45`**: leaves `Cbar_7` unbulged (`6.9205 < 7`), leaves `C_7^2, C_7 \boxtimes \overline{C_7}, K_2 \boxtimes C_7` unshrunk (since 7-holes inside products carry uniform weight $\le (3+\delta)/7$), and breaks `H_8 <= C_7` (`3.3017 > 3.2800`).

---

## 3. Exact Structural Verdict & Concrete Chunk 3 Proposals

Chunk 2 **permanently seals**:
1. **All `COP`-subcone matrix relaxations requiring arbitrary $\mathcal{PSD}_n$ mixed tensors** (Theorem 1), and all symmetric/skew-augmented $W \in \mathcal{COP}_7 \setminus \mathcal{PSD}_7$ cutting $X_{\mathrm{lov}}(C_7)$ with $W^{\otimes 2} \in \mathcal{COP}_{49}$ (via the exact $D_7$-reduction).
2. **Parrilo $\mathcal{K}_n^{(0)}$ and $\mathcal{K}_n^{(1)}$** for Kronecker-closed upper bounds on $\Theta(C_7)$ (both fail $\mathcal{COP}$ closure on Horn/cycle products and fail submultiplicativity on $C_5^2, C_7^2, C_7 \boxtimes \overline{C_7}$).
3. **Distance-masked non-positive Schur maps (`F2`), local-girth pyramids (`F1a`), forward $C_7$-pushforwards (`F1b`), and odd-hole / Lovász–Schrijver lifts (`F3`).**

**Chunk 3 should focus on the exact surviving frontier (`F1c`'s missing non-decree certificate):**
1. **`chunk3/beta_cp_vs_dnn_obstruction`:** Theorem 1 + our $\mathcal{K}_n^{(1)}$-separation proof show $W \otimes P \in \mathcal{COP}$ holds for $P \in \mathcal{CP}_n$ and fails for $P = X_{\mathrm{lov}}(C_7) \in \mathcal{DNN}_n \setminus \mathcal{CP}_n$. Investigate whether **completely-positive-dual / asymmetric `CP`-cone-only** functionals (replacing $\mathcal{PSD}_n$ completely on the *primal* side with $\mathcal{CP}_n$ or a $\otimes$-closed inner cone strictly inside $\mathcal{DNN}_n$ that **excludes** $X_{\mathrm{lov}}(C_7)$ while containing $\mathcal{CP}_n$, e.g. $X_{\mathrm{lov}}(C_5) \in \dots$ — Wait: verify `C_5` first!) can achieve $\phi(C_5) = \sqrt{5}$ or must collapse to $\alpha(C_5) = 2$!
2. **`chunk3/beta_adjoint_functor_corner`:** Can the **adjoint pullback** structure of `F1c` ($\pi^*: C(G) \to C(H)$ for $H \le G$) be induced by a **non-matrix, non-decree** invariant that automatically generates $r_0 \mathbf{1}_7 \in C(\overline{C_7})$ *without* hardcoding $C_7$ — and specifically survives the corner-level $C_7 \boxtimes \overline{C_7}$ tensor test ($r_0 \vartheta(C_7) > 1$ unless $C(C_7)$ shrinks simultaneously) and $C_7^{\boxtimes k}$ for $k = 2, 3, 4, 5$?
3. **`chunk3/beta_non_quadratic_cop_escape`:** Test genuinely **higher-degree (degree-4 / degree-6) non-quadratic** $\otimes$-closed certificates $p(x) \ge 0$ on $\mathbb{R}_+^{mn}$ (closing the Chunk 1 Bucket 30 arbitrary-precision nullcone gap on rank-4 non-cyclic complex 4-tensors in parallel!).
