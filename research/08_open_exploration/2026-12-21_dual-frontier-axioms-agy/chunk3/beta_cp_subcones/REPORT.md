# Team `Beta-CP-Closed-Subcones` — Chunk 3 Report

**Program:** Beta (Species 2 — Hadamard-Power No-Go Classification & $\mathcal{CP}$-Closed Asymmetric Subcones)  
**Deliverables:** [script.py](script.py) (`115.21 s`, Python 3.15, exit `0`, **zero warnings under `-W error`**) · [results.json](results.json)  
**Calibration Anchors:** $\Theta_{\mathrm{LB}}(C_7) = 3.2588407547461085$ (`C23`), $\vartheta(C_7) = 3.317667207394$, $\vartheta(\overline{C_7}) = 2.109916264175$, $\sqrt{5} = 2.236067977500$, $\vartheta(H_8) = 3.30169435$, $\overline{H_8} \equiv P_6$ (`3.0`), $\vartheta(G_{27}) = 9.0$ (Haemers rank `7`, $\Theta(G_{27}) \le 7$, $\alpha(G_{27}) = 6$).

---

## Executive Summary

| Question / Family | Verdict | Core Certified Result |
|---|---|---|
| **Exact Primal/Dual Direction Table** | **`PROVED`** | $\alpha \le \phi_{\mathcal{K}}$ needs $\mathcal{CP}_n \subseteq \mathcal{K}_n \iff \mathcal{K}_n^* \subseteq \mathcal{COP}_n$; submultiplicativity $\phi(G \boxtimes H) \le \phi(G)\phi(H)$ needs **dual** $\otimes$-closure ($\mathcal{K}_m^* \otimes \mathcal{K}_n^* \subseteq \mathcal{K}_{mn}^*$, $J_n \in \mathcal{K}_n^*$). **Primal** $\otimes$-closure ($\mathcal{K}_m \otimes \mathcal{K}_n \subseteq \mathcal{K}_{mn}$) yields **super**multiplicativity ($\phi(G \boxtimes H) \ge \phi(G)\phi(H)$). |
| **Nonnegative Hadamard-Power Cones $S_n^{(\alpha)}$** (all 10 $\alpha \in [0.25, 3.0]$) | **`PROVED` (`NO-GO`)** | Dual $\phi_{(S^{(\alpha)})^*}^{\mathrm{dual}}(G) = +\infty$ on every non-complete graph ($S_n^{(\alpha)} \subseteq \mathcal{NN}_n$ cannot match $-1$ on non-edges). Primal $\phi_{S^{(\alpha)}}^{\mathrm{primal}}$ is **supermultiplicative**: $\alpha = 1/k \in \{0.25, 0.5\}$ collapse into $\mathcal{DNN}_n$ (giving `C_5=2.0, C_7=3.0`); $\alpha = 0.75$ is strictly incomparable w/ $\mathcal{PSD}_n$ (`C_5=2.0529`, `C_5^2=5.0 > 2.0529^2`); $\alpha > 1$ are strictly looser than $\vartheta$ and violate submultiplicativity (`C_5^2=8.9717 > 2.5723^2` at $\alpha=2$). Every slice $\hat{S}_n^{(\alpha)}$ ($\alpha \ne 1$) is **strictly non-convex** (explicit $3\times 3$ unit-diagonal counterexamples, incl. $\alpha=2.0$: `det = -0.116`). |
| **Signed Hadamard-Power Cones $\tilde{S}_n^{(\alpha)}$** (all 10 $\alpha \in [0.25, 3.0]$) | **`PROVED` (`NO-GO`)** | **Total dichotomy theorem:** $\mathcal{PSD}_n \subseteq \tilde{S}_n^{(\alpha)}$ and $\tilde{S}_m^{(\alpha)} \otimes \tilde{S}_n^{(\alpha)} \subseteq \tilde{S}_{mn}^{(\alpha)}$ hold for **all** $\alpha > 0$, so by Chunk 2 Theorem 1, $(\tilde{S}_n^{(\alpha)} \subseteq \mathcal{COP}_n\ \forall n) \iff (\tilde{S}_n^{(\alpha)} = \mathcal{PSD}_n\ \forall n)$. **All 9 non-1.0 scanned $\alpha$ violate $\mathcal{COP}$** (explicit `M ⊗ P_2` violations for $\alpha \in \{0.25, 0.50, 0.75\}$; explicit $3\times 3$ `M_eps` for all $\alpha > 1$). Slice dual formula $\phi_{\hat{\tilde{S}}^{(\alpha)}}^{\mathrm{dual}}(G) = 1 + (\vartheta(G)-1)^{1/\alpha}$ is **exact** (`> vartheta` for $\alpha < 1$, unsound `< alpha` for $\alpha > 1$). |
| **Dual $(S_n^{(0.5)})^*$ & Signed-Square $Q_n^{(2)}$** | **`REFUTED`** | `Horn_H5`, `Wd_330`, `Wd_3I3A` all test inside $(S_n^{(0.5)})^*$ (`min <W, Y^2> >= 0`), proving $(S_m^{(0.5)})^* \otimes (S_n^{(0.5)})^* \not\subseteq \mathcal{COP}_{mn}$ (`-0.6000`, `-0.0175`). Similarly $\mathcal{PSD}_n \subseteq Q_n^{(2)} = \operatorname{cone}\{M \in \mathcal{COP}_n : M^{\circ 2} \succeq 0\}$ contains both `Horn_H5` and `Wd_330` (`min_eig(M^2)=+3.995`), so $Q_m^{(2)} \otimes Q_n^{(2)} \not\subseteq \mathcal{COP}_{mn}$ (`-0.3044`, `-0.0134`). |
| **FitzGerald–Horn Sandwich $\mathcal{H}_n^{(\alpha)} = \operatorname{cone}\{X \in \mathcal{DNN}_n : X^{\circ \alpha} \succeq 0\}$** | **`PROVED` (new algebraic identity) + `REFUTED` as UB** | **Exact algebraic identity:** for $s = 2\cos(\pi/7)$ ($s^3-s^2-2s+1=0$), $X_{\mathrm{lov}}(C_7) = \frac{1}{7}(I + (s-1)A_2 + \frac{1}{s+1}A_3)$ satisfies $\lambda_2(X_{\mathrm{lov}}(C_7)^{\circ 2}) = 0$ identically. Hence for every $\alpha \in (1, 2)$, $X_{\mathrm{lov}}(C_7) \notin \mathcal{H}_7^{(\alpha)}$ while $X_{\mathrm{lov}}(C_5) \in \mathcal{H}_5^{(\alpha)}$ and $X_{\mathrm{lov}}(\overline{C_7}) \in \mathcal{H}_7^{(\alpha)}$ (`C_5 = sqrt(5)`, `Cbar_7 = 2.109916`, `H_8 = 3.301694` for $\alpha \ge 1.40$, **`C_7 = 3.301886`** at $\alpha=1.50$). Yet $\mathcal{H}_n^{(\alpha)}$ is **primal** $\otimes$-closed — **strictly supermultiplicative**, failing polarity (`6.9667 < 7`) and `C_7^2` (`sqrt(C_7^2_LB) = 3.307789 > 3.301886` via `I_10_avg` blend). |
| **45-Check Gate v9+ Gauntlet** | **`0` winners** | Best non-baseline is `H_n^(1.50)` (`4/45` failures: polarity, `C_7^2`, `C_7xCbar_7`, `K_2xC_7`). Every valid $\mathcal{CP}$-closed cone family scanned either equals/exceeds $\vartheta$ or is **supermultiplicative** rather than submultiplicative. |

---

## 1. Exact Primal / Dual Inequality Table

For a simple graph $G = ([n], E)$, edge-support subspace $S_E = \{Y \in \mathbb{S}^n : Y_{ii}=0,\; Y_{ij}=0\ \forall \{i,j\} \notin E\}$, closed convex cone $\mathcal{K}_n \subseteq \mathbb{S}^n$, and dual cone $\mathcal{K}_n^* = \{W \in \mathbb{S}^n : \langle W, X \rangle \ge 0\ \forall X \in \mathcal{K}_n\}$, define:
$$\phi_{\mathcal{K}}^{\mathrm{primal}}(G) = \max\{\langle J_n, X\rangle : \operatorname{tr}(X)=1,\; X_E=0,\; X \in \mathcal{K}_n\}, \qquad \phi_{\mathcal{K}}^{\mathrm{dual}}(G) = \min\{\lambda : \lambda I_n - J_n \in \mathcal{K}_n^* + S_E\}.$$

| Property | Exact Cone Condition | Direction for $\phi_{\mathcal{K}}(G)$ | Why $\mathcal{CP}_n$ / $\mathcal{COP}_n$ / $\mathcal{PSD}_n$ Behaves As It Does |
|---|---|---|---|
| **Soundness** $\alpha(G) \le \phi_{\mathcal{K}}(G)$ | $\mathcal{CP}_n \subseteq \mathcal{K}_n \iff \mathcal{K}_n^* \subseteq \mathcal{COP}_n$ | Lower bound $\phi \ge \alpha$ | $\frac{1}{|I|}\mathbf{1}_I\mathbf{1}_I^T \in \mathcal{CP}_n$ achieves $|I|$ |
| **Below Lovász** $\phi_{\mathcal{K}}(G) \le \vartheta(G)$ | Implied by $\mathcal{K}_n \subseteq \mathcal{PSD}_n \iff \mathcal{PSD}_n \subseteq \mathcal{K}_n^*$ | Smaller $\mathcal{K}_n$ $\Rightarrow$ larger $\mathcal{K}_n^*$ $\Rightarrow$ lower $\phi$ | `W ∈ K_7* \ PSD_7` cutting `X_lov(C_7)` is necessary for $\phi(C_7) < \vartheta(C_7)$ |
| **Above Lovász** $\phi_{\mathcal{K}}(G) \ge \vartheta(G)$ | Implied by $\mathcal{PSD}_n \subseteq \mathcal{K}_n \iff \mathcal{K}_n^* \subseteq \mathcal{PSD}_n$ | Larger $\mathcal{K}_n$ $\Rightarrow$ smaller $\mathcal{K}_n^*$ $\Rightarrow$ higher $\phi$ | $\mathcal{K}_n = S_n^{(2)}$ (or $\mathcal{K}_n^* \subseteq \mathcal{PSD}_n$) cannot beat $\vartheta$ |
| **Submultiplicativity** $\phi(G \boxtimes H) \le \phi(G)\phi(H)$ | **Dual** closure: $\mathcal{K}_m^* \otimes \mathcal{K}_n^* \subseteq \mathcal{K}_{mn}^*$ and $J_n \in \mathcal{K}_n^*$ | **Valid UB on $\Theta(G)$** (and implies $\phi(G)\phi(\overline{G}) \ge n$) | Holds for $\mathcal{PSD}_n$; **fails for $\mathcal{COP}_n$** ($\alpha(C_5^2)=5 > 2^2=4$) |
| **Supermultiplicativity** $\phi(G \boxtimes H) \ge \phi(G)\phi(H)$ | **Primal** closure: $\mathcal{K}_m \otimes \mathcal{K}_n \subseteq \mathcal{K}_{mn}$ | **NOT a UB on $\Theta(G)$** ($\lim_k \phi(G^{\boxtimes k})^{1/k}$ ascends) | Holds for $\mathcal{CP}_n$ ($\alpha$), $S_n^{(\alpha)}$, and $\mathcal{H}_n^{(\alpha)}$ |
| **Dual non-clique feasibility** | $\mathcal{K}_n^*$ must contain matrices with $-1$ on non-edges | Required for $\phi_{\mathcal{K}}^{\mathrm{dual}}(G) < \infty$ | **Eliminates all $\mathcal{K}_n^* \subseteq \mathcal{NN}_n$** (incl. $S_n^{(\alpha)}$ on the dual side!) |

*(Baseline note: `X_lov` min entries are `0.0` on `C_5, C_7, Cbar_7, H_8, Hbar_8` — so $\vartheta' = \vartheta$ on all five — while `X_lov(P_6)` has min entry `-0.00254273`, yet $\vartheta'(P_6) = \vartheta(P_6) = 3.0$.)*

---

## 2. Complete Hadamard-Power Cones Scan ($\alpha \in \{0.25, 0.5, 0.75, 1.0, 1.2, 1.4, 1.5, 1.75, 2.0, 3.0\}$)

### 2.1 Nonnegative Hadamard-Power Cones $S_n^{(\alpha)} = \operatorname{cone}\{M \in \mathbb{S}^n : M \ge 0,\; M^{\circ \alpha} \succeq 0\}$

**Structural Theorem (`PROVED`):**
1. **$\mathcal{CP}_n \subseteq S_n^{(\alpha)} \subseteq \mathcal{NN}_n \subseteq \mathcal{COP}_n$ for ALL $\alpha > 0$:** rank-1 $vv^T$ ($v \ge 0$) satisfies $(vv^T)^{\circ \alpha} = (v^{\circ \alpha})(v^{\circ \alpha})^T \succeq 0$, and nonnegativity holds on every generator.
2. **Exact primal $\otimes$-closure for ALL $\alpha > 0$:** $(M_1 \otimes M_2)^{\circ \alpha} = M_1^{\circ \alpha} \otimes M_2^{\circ \alpha} \succeq 0 \implies S_m^{(\alpha)} \otimes S_n^{(\alpha)} \subseteq S_{mn}^{(\alpha)}$.
3. **Dual parameter is identically $+\infty$ on every non-complete graph:** since $S_n^{(\alpha)} \subseteq \mathcal{NN}_n$, no matrix $W \in S_n^{(\alpha)}$ can satisfy $W_{ij} = -1 < 0$ on a non-edge $\{i,j\} \notin E(G)$.
4. **$\mathcal{PSD}_n$-containment threshold (Schur product theorem + FitzGerald–Horn 1977):**
   - For $1/\alpha \in \mathbb{N}$ ($\alpha \in \{0.25, 0.5, 1.0\}$): $M^{\circ \alpha} \succeq 0 \implies M = (M^{\circ \alpha})^{\circ (1/\alpha)} \succeq 0$, hence **$S_n^{(\alpha)} \subseteq \mathcal{DNN}_n \subseteq \mathcal{PSD}_n$**.
   - For $\alpha \in (0, 1)$ with $1/\alpha \notin \mathbb{N}$ (e.g. $\alpha = 0.75, \beta = 4/3$): **FitzGerald–Horn violation on $n=4$** gives $M \in S_4^{(0.75)} \setminus \mathcal{PSD}_4$ (`min_eig(Y^{4/3}) = -3.627e-2`).
   - For **ALL $\alpha > 1$** and $n \ge 3$: the explicit $3 \times 3$ matrix $M(a) = \begin{pmatrix}1 & a & a\\ a & 1 & 0\\ a & 0 & 1\end{pmatrix}$ with $a \in (2^{-1/2}, 2^{-1/(2\alpha)})$ satisfies $M \ge 0$, $M^{\circ \alpha} \succ 0$, and $\lambda_{\min}(M) < 0$, proving **$S_n^{(\alpha)} \not\subseteq \mathcal{PSD}_n$**.
   - Reverse inclusion $\mathcal{DNN}_n \subseteq S_n^{(\alpha)}$ holds **iff** $\alpha \in \mathbb{N}$ ($\alpha = 1, 2, 3$); explicit FitzGerald–Horn $n=4$ violations refute all non-integer $\alpha$ tested.
5. **Slice non-convexity for ALL $\alpha \ne 1.0$:** $\hat{S}_n^{(\alpha)} = \{M \ge 0 : M^{\circ \alpha} \succeq 0\}$ is **strictly non-convex** for every $\alpha \ne 1.0$ — including $\alpha = 2.0$ and $\alpha = 3.0$! For $\alpha > 1$, unit-diagonal $3 \times 3$ boundary pairs $M_1, M_2 \in \partial \hat{S}_3^{(\alpha)}$ give $\det\!\bigl((\frac{M_1+M_2}{2})^{\circ \alpha}\bigr) < 0$: `1.20: -0.011`, `1.40: -0.034`, `1.50: -0.053`, `1.75: -0.082`, **`2.00: -0.116`**, **`3.00: -0.220`**. *(Corrects the naive `conv=True` impression from small-sample random testing; for the **conic hull** $S_n^{(\alpha)}$, any linear objective over $\{\operatorname{tr}=1, X_E=0\}$ still attains its max on $\hat{S}_n^{(\alpha)}$.)*

| $\alpha$ | $S_n^{(\alpha)} \subseteq \mathcal{PSD}_n$ | $\mathcal{DNN}_n \subseteq S_n^{(\alpha)}$ | Non-PSD witness | `DNN⊄S` witness ($n=4$) | Slice $\hat{S}_n^{(\alpha)}$ convex? |
|---:|:---:|:---:|---|---|:---:|
| `0.25` | **yes** (Schur) | no | — | `e = -1.076e-1` | no |
| `0.50` | **yes** (Schur) | no | — | `e = -1.776e-1` | no |
| `0.75` | **no** (FH $n=4$) | no | `FH n=4, e=-3.627e-2` | `e = -1.581e-1` | no |
| `1.00` | **yes** (`DNN`) | **yes** (`DNN`) | — | — | **yes** |
| `1.20` | **no** ($3\times 3$) | no | `a=0.7281, eM=-0.0297, eMa=+0.0336` | `e = -1.891e-2` | no (`det=-0.011`) |
| `1.40` | **no** ($3\times 3$) | no | `a=0.7439, eM=-0.0520, eMa=+0.0654` | `e = -4.524e-2` | no (`det=-0.034`) |
| `1.50` | **no** ($3\times 3$) | no | `a=0.7504, eM=-0.0612, eMa=+0.0807` | `e = -5.719e-2` | no (`det=-0.053`) |
| `1.75` | **no** ($3\times 3$) | no | `a=0.7637, eM=-0.0801, eMa=+0.1176` | `e = -6.238e-2` | no (`det=-0.082`) |
| `2.00` | **no** ($3\times 3$) | **yes** (Schur) | `a=0.7740, eM=-0.0946, eMa=+0.1528` | — | no (`det=-0.116`) |
| `3.00` | **no** ($3\times 3$) | **yes** (Schur) | `a=0.7990, eM=-0.1300, eMa=+0.2786` | — | no (`det=-0.220`) |

**Full 13-Graph Table — Primal $\phi_{S^{(\alpha)}}^{\mathrm{primal}}(G)$ (`PowCone3D` exact on VT graphs for $\alpha \ge 1$; multi-start Frank-Wolfe + VT + max-IS for $\alpha < 1$):**

*(Note: for $\alpha \ge 1.2$, `P_3` displays `1.9802` from the conditioned `d_i >= 0.02` alternating-diagonal routine; the exact rank-1 independent-set atom $\frac{1}{2}\mathbf{1}_{\{0,2\}}\mathbf{1}_{\{0,2\}}^T \in \mathcal{CP}_3 \subseteq S_3^{(\alpha)}$ achieves exact `P_3 = 2.0000`. For $\alpha = 2.0$, `G_27` uses the exact Bose–Mesner closed form $1 + 16\cdot 2^{-1/\alpha}$.)*

| $\alpha$ | `K_2` | `P_3` | `C_4` | `P_6` | `C_5` | `C_5^2` | `C_7` | `Cbar_7` | `C_7^2` | `C_7⊠Cbar_7` | `H_8` | `Hbar_8` | `G_27` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `1.0000` | `2.0000` | `2.0000` | `3.0000` | `2.0000` | `5.0000` | `3.0000` | `2.0000` | `10.0000` | `7.0000` | `3.0000` | `3.0000` | `6.0000` |
| `0.50` | `1.0000` | `2.0000` | `2.0000` | `3.0000` | `2.0000` | `5.0000` | `3.0000` | `2.0000` | `10.0000` | `7.0000` | `3.0000` | `3.0000` | `6.0000` |
| `0.75` | `1.0000` | `2.0000` | `2.0000` | `3.0000` | **`2.0529`** | `5.0000` | `3.0000` | `2.0000` | `10.0000` | `7.0000` | `3.0000` | `3.0000` | `6.0000` |
| `1.00` | `1.0000` | `2.0000` | `2.0000` | `3.0000` | `2.2361` | `5.0000` | `3.3177` | `2.1099` | `11.0069` | `7.0000` | `3.3017` | `3.0000` | `9.0000` |
| `1.20` | `1.0000` | `2.0000`* | `2.0000` | `3.1604` | `2.3393` | `6.0299` | `3.5115` | `2.2244` | `13.5170` | `8.9414` | `3.5123` | `3.0075` | `9.9797` |
| `1.40` | `1.0000` | `2.0000`* | `2.0000` | `3.2921` | `2.4183` | `6.9269` | `3.6664` | `2.3133` | `15.7134` | `10.7228` | `3.6806` | `3.1005` | `10.7521` |
| `1.50` | `1.0000` | `2.0000`* | `2.0000` | `3.3481` | `2.4511` | `7.3297` | `3.7326` | `2.3506` | `16.7029` | `11.5480` | `3.7524` | `3.1432` | `11.0794` |
| `1.75` | `1.0000` | `2.0000`* | `2.0000` | `3.4664` | `2.5192` | `8.2207` | `3.8730` | `2.4285` | `18.8986` | `13.4251` | `3.9040` | `3.2370` | `11.7673` |
| `2.00` | `1.0000` | `2.0000`* | `2.0000` | `3.5608` | `2.5723` | `8.9717` | `3.9858` | `2.4899` | `20.7569` | `15.0598` | `4.0252` | `3.3171` | `12.3138` |
| `3.00` | `1.0000` | `2.0000`* | `2.0000` | `3.8022` | `2.7036` | `11.0475` | `4.2769` | `2.6436` | `25.9480` | `19.8147` | `4.3360` | `3.5448` | `13.6998` |

- **Notable `S_n^{(0.75)}` finding:** The `D_5`-circulant attains `1 + 2((\sqrt{5}-1)/2)^{4/3} = 2.052882` strictly between $\alpha(C_5)=2$ and $\sqrt{5}$ (while `C_7` circulant gives `2.835593 < 3 = alpha(C_7)`, beaten by the rank-1 3-IS atom), and **`C_5^2 >= 5 > 2.052882^2 = 4.2143`** immediately exhibits strict supermultiplicativity.
- **Extra `S_5^{(0.5)}` vs $\mathcal{CP}_5$ check:** `5/5` random $Y^{\circ 2}$ ($Y \in \mathcal{DNN}_5$) and $X_{\mathrm{lov}}(C_5)^{\circ 2}$ all stayed strictly positive under $\mathcal{K}_5^{(1)}$ separation (`min_ip_K1 = +0.0014` to `+0.0472`).
- **Extra dual $(S_n^{(0.5)})^*$ obstruction:** Adversarial Frank-Wolfe minimization of $\langle W, Y^{\circ 2}\rangle$ over $Y \in \mathcal{DNN}_n$ returns `Horn_H5: +0.000000`, `Wd_330: +0.000002`, `Wd_3I3A: +0.000000` — all **numerically inside** $(S_n^{(0.5)})^*$, yet `Horn_H5 ⊗ Horn_H5` (`-0.600000`) and `Wd_330 ⊗ Wd_330` (`-0.017470`) strictly leave $\mathcal{COP}$, ruling out dual $\otimes$-closure.

---

### 2.2 Signed Hadamard-Power Cones $\tilde{S}_n^{(\alpha)} = \operatorname{cone}\{M \in \mathbb{S}^n : f_\alpha(M) \succeq 0\}$, $f_\alpha(x) = \operatorname{sgn}(x)|x|^\alpha$

**Total Dichotomy Theorem (`PROVED`):**
1. **$\mathcal{PSD}_n \subseteq \tilde{S}_n^{(\alpha)}$ for ALL $\alpha > 0$:** since $f_\alpha(vv^T) = f_\alpha(v)f_\alpha(v)^T \succeq 0$ for every $v \in \mathbb{R}^n$ and $\mathcal{PSD}_n = \operatorname{cone}\{vv^T\}$.
2. **Exact $\otimes$-closure for ALL $\alpha > 0$:** since $f_\alpha(xy) = f_\alpha(x)f_\alpha(y)$, we have $\tilde{S}_m^{(\alpha)} \otimes \tilde{S}_n^{(\alpha)} \subseteq \tilde{S}_{mn}^{(\alpha)}$.
3. **Chunk 2 Theorem 1 collapse:** since $\mathcal{PSD}_2 \subseteq \tilde{S}_2^{(\alpha)}$,
   $$\bigl(\tilde{S}_n^{(\alpha)} \subseteq \mathcal{COP}_n\ \forall n\bigr) \quad \Longleftrightarrow \quad \bigl(\tilde{S}_n^{(\alpha)} = \mathcal{PSD}_n\ \forall n\bigr).$$
4. **Universal kill for ALL $\alpha > 1$ ($n \ge 3$):** take $M_\varepsilon = I_3 - (0.5+\varepsilon)(J_3-I_3)$ with $0 < \varepsilon < 2^{-1/\alpha}-0.5$; then $\mathbf{1}^T M_\varepsilon \mathbf{1} = -6\varepsilon < 0$ ($M_\varepsilon \notin \mathcal{COP}_3$) while $f_\alpha(M_\varepsilon) \succ 0$.
5. **Verified kills for ALL tested $\alpha \in (0, 1)$ (Hiai / Horn odd-power theorem):** explicit $Y \in \mathcal{PSD}_n$ with $M = f_{1/\alpha}(Y) \not\succeq 0$, forcing $M \otimes (vv^T) \in \tilde{S}_{2n}^{(\alpha)} \setminus \mathcal{COP}_{2n}$ ($v=[1,-1]^T$):
   - $\alpha = 0.25$ ($\beta = 4$): `n = 7` rank-2 Toeplitz $Y_{ij} = \cos((i-j)\theta)$ ($\theta = 0.449164$), $\lambda_{\min}(M) = -0.020525$, **`M ⊗ P_2` = `-0.002932`** (`∉ COP_14`).
   - $\alpha = 0.50$ ($\beta = 2$): `n = 5`, $\lambda_{\min}(M) = -0.109341$, **`M ⊗ P_2` = `-0.021966`** (`∉ COP_10`).
   - $\alpha = 0.75$ ($\beta = 4/3$): `n = 4`, $\lambda_{\min}(M) = -0.016171$, **`M ⊗ P_2` = `-0.004175`** (`∉ COP_8`).
   *(In general, $f_{1/\alpha}$ preserves $\mathcal{PSD}_n$ for all $n$ iff $1/\alpha \in \{1, 3, 5, \dots\}$, in which case $\tilde{S}_n^{(\alpha)} = \mathcal{PSD}_n$ identically.)*

**Exact Slice Dual Formula (`PROVED` & verified on `C_5` to `< 1.9e-9`):**  
For $W = (\lambda - 1)I_n - A_{\overline{G}} + Y_E$, since $f_\alpha(-1) = -1$ and $f_\alpha(\lambda - 1) = (\lambda - 1)^\alpha$,
$$\phi_{\hat{\tilde{S}}^{(\alpha)}}^{\mathrm{dual}}(G) = 1 + \bigl(\vartheta(G) - 1\bigr)^{1/\alpha}.$$

| $\alpha$ | `== PSD`? | `<= COP` all $n$? | Witness | `K_2` | `P_3` | `C_4` | `P_6` | `C_5` | `C_5^2` | `C_7` | `Cbar_7` | `C_7^2` | `C_7⊠Cbar_7` | `H_8` | `Hbar_8` | `G_27` |
|---:|:---:|:---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | no | **no** | Toeplitz `n=7`, `T1=-0.00293` | `1.000` | `2.000` | `2.000` | `17.000` | `3.334` | `257.000` | `29.854` | `2.518` | `10028.69` | `1297.00` | `29.067` | `17.000` | `4097.00` |
| `0.50` | no | **no** | `n=5`, `T1=-0.02197` | `1.000` | `2.000` | `2.000` | `5.000` | `2.528` | `17.000` | `6.372` | `2.232` | `101.14` | `37.000` | `6.298` | `5.000` | `65.000` |
| `0.75` | no | **no** | `n=4`, `T1=-0.00418` | `1.000` | `2.000` | `2.000` | `3.520` | `2.327` | `7.350` | `4.067` | `2.149` | `22.564` | `11.903` | `4.039` | `3.520` | `17.000` |
| `1.00` | **yes** | **yes** | Baseline $\vartheta(G)$ | `1.000` | `2.000` | `2.000` | `3.000` | `2.236` | `5.000` | `3.318` | `2.110` | `11.007` | `7.000` | `3.302` | `3.000` | `9.000` |
| `1.20` | no | **no** | $3\times 3$ `1^TM1=-0.184` | `1.000` | `2.000` | `2.000` | `2.782` | `2.193` | `4.175` | `3.015` | `2.091` | `7.817` | `5.451` | `3.003` | `2.782` | `6.657` |
| `1.40` | no | **no** | $3\times 3$ `1^TM1=-0.329` | `1.000` | `2.000` | `2.000` | `2.641` | `2.163` | `3.692` | `2.823` | `2.077` | `6.182` | `4.596` | `2.814` | `2.641` | `5.416` |
| `1.50` | no | **no** | $3\times 3$ `1^TM1=-0.390` | `1.000` | `2.000` | `2.000` | `2.587` | `2.152` | `3.520` | `2.751` | `2.072` | `5.644` | `4.302` | `2.743` | `2.587` | `5.000` |
| `1.75` | no | **no** | $3\times 3$ `1^TM1=-0.519` | `1.000` | `2.000` | `2.000` | `2.486` | `2.129` | `3.208` | `2.617` | `2.061` | `4.729` | `3.784` | `2.610` | `2.486` | `4.281` |
| `2.00` | no | **no** | $3\times 3$ `1^TM1=-0.621` | `1.000` | `2.000` | `2.000` | `2.414` | `2.112` | `3.000` | `2.522` | `2.054` | `4.163` | `3.450` | `2.517` | `2.414` | `3.828` |
| `3.00` | no | **no** | $3\times 3$ `1^TM1=-0.881` | `1.000` | `2.000` | `2.000` | `2.260` | `2.073` | `2.587` | `2.323` | `2.035` | `3.155` | `2.817` | `2.320` | `2.260` | `3.000` |

**Complete Entrywise-Power No-Go Verdict:** Across ALL scalar $\alpha > 0$, neither nonnegative Hadamard-power cones $S_n^{(\alpha)}$ (dual infeasible on non-cliques; primal supermultiplicative) nor signed Hadamard-power cones $\tilde{S}_n^{(\alpha)}$ ($\mathcal{PSD}_n \subseteq \tilde{S}_n^{(\alpha)}$ forces either $= \mathcal{PSD}_n$ or $\not\subseteq \mathcal{COP}_{2n}$) can produce a valid Shannon-capacity upper bound beating $\vartheta(C_7)$.

---

## 3. $\mathcal{CP}$-Only Asymmetric Subcones & FitzGerald–Horn Sandwich $\mathcal{H}_n^{(\alpha)}$

### 3.1 Exact Algebraic Discovery on $\mathcal{H}_n^{(\alpha)} = \operatorname{cone}\{X \in \mathcal{DNN}_n : X^{\circ \alpha} \succeq 0\}$

By FitzGerald–Horn (1977), for non-integer $\alpha \in (1, 2)$, $\mathcal{H}_n^{(\alpha)}$ is a **genuinely new, $\otimes$-closed cone strictly sandwiched** between $\mathcal{CP}_n$ and $\mathcal{DNN}_n$:
$$\mathcal{CP}_n \subseteq \mathcal{H}_n^{(\alpha)} \subsetneq \mathcal{DNN}_n \subseteq \mathcal{PSD}_n, \qquad \mathcal{H}_m^{(\alpha)} \otimes \mathcal{H}_n^{(\alpha)} \subseteq \mathcal{H}_{mn}^{(\alpha)}.$$

**Exact Algebraic Identity (`PROVED` to `1.94e-16`):** Let $s = 2\cos(\pi/7) = 1.801937735805$ (root of $s^3 - s^2 - 2s + 1 = 0$). Then the exact Lovász optimum for $C_7$ is
$$X_{\mathrm{lov}}(C_7) = \frac{1}{7}\!\left(I_7 + (s - 1) A_2 + \frac{1}{s + 1} A_3\right), \qquad \vartheta(C_7) = \frac{7s}{s+2},$$
and the $k = 2$ eigenvalue of $X_{\mathrm{lov}}(C_7)^{\circ 2}$ vanishes **identically**:
$$\lambda_2\bigl(X_{\mathrm{lov}}(C_7)^{\circ 2}\bigr) = \frac{1}{49}\!\left(1 - s(s - 1)^2 + \frac{s^2 - 2}{(s + 1)^2}\right) = \mathbf{0}!$$

Consequently, for **every** $\alpha \in (1, 2)$, $X_{\mathrm{lov}}(C_7) \notin \mathcal{H}_7^{(\alpha)}$ strictly, whereas $X_{\mathrm{lov}}(C_5) \in \mathcal{H}_5^{(\alpha)}$ and $X_{\mathrm{lov}}(\overline{C_7}) \in \mathcal{H}_7^{(\alpha)}$ remain **strictly feasible** (`C_5 = sqrt(5)`, `Cbar_7 = 2.109916`, and for $\alpha \ge 1.40$, `H_8 = 3.301694`)!

| $\alpha$ | `X_lov(C_7)^oα` `λ_min` (norm) | `X_lov(H_8)^oα` `λ_min` | `D_7`-opt `φ(C_7)` | `φ(C_7)·φ(Cbar_7)` | `C_7^2` `I_10_avg` blend `t_min` | `sqrt(φ(C_7^2) LB)` | Supermult. at `k=2`? |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| `1.20` | `-0.020471` | `-6.47e-05` | `3.304646` | `6.97253` (`< 7`) | `0.0950` | `3.303219` | no (fails polarity!) |
| `1.40` | `-0.028204` | `+2.72e-04` | **`3.301262`** | `6.96539` (`< 7`) | `0.0775` | **`3.305886`** | **YES** (`> 3.301262`) |
| `1.50` | `-0.028178` | `+4.63e-04` | **`3.301886`** | `6.96670` (`< 7`) | `0.0650` | **`3.307789`** | **YES** (`> 3.301886`) |
| `1.75` | `-0.019079` | `+8.31e-04` | `3.307805` | `6.97919` (`< 7`) | `0.0350` | **`3.312352`** | **YES** (`> 3.307805`) |
| `1.90` | `-0.008625` | `+9.46e-04` | `3.313386` | `6.99097` (`< 7`) | — | `3.315390` | **YES** (`> 3.313386`) |
| `2.00` | **`0.000000`** | `+9.80e-04` | `3.317667` | `7.00000` | `0.0000` | `3.317667` | exact $\vartheta$ |
| `2.50` | `+0.057142` | `+8.27e-04` | `3.317667` | `7.00000` | `0.0000` | `3.317667` | exact $\vartheta$ |

- **Why $\mathcal{H}_n^{(\alpha)}$ still fails as a Shannon upper bound:** It is $\otimes$-closed on the **primal** side, so $\phi_{\mathcal{H}^{(\alpha)}}^{\mathrm{primal}}(G^{\boxtimes k})^{1/k}$ is **supermultiplicative** (and converges upward from below $\vartheta(C_7)$, never giving a single-letter upper bound on $\Theta(C_7)$). On $C_7 \boxtimes \overline{C_7}$, the rank-1 indicator $\frac{1}{7}\mathbf{1}_{I_7}\mathbf{1}_{I_7}^T \in \mathcal{CP}_{49} \subseteq \mathcal{H}_{49}^{(\alpha)}$ pins $\phi(C_7 \boxtimes \overline{C_7}) = 7.0 > \phi(C_7)\phi(\overline{C_7})$. On $C_7^{\boxtimes 2}$, blending $X_{\mathrm{lov}}(C_7)^{\otimes 2}$ with the $\mathbb{Z}_7 \times \mathbb{Z}_7$ orbit average of $I_{10}$ already beats $\phi_{\mathcal{H}^{(\alpha)}}(C_7)^2$ for every $\alpha \in \{1.40, 1.50, 1.75, 1.90\}$.

### 3.2 Additional Asymmetric Cones Tested

- **Signed-square-PSD $\cap$ COP cone** $Q_n^{(2)} = \operatorname{cone}\{M \in \mathcal{COP}_n : M^{\circ 2} \succeq 0\}$: allows $-1$ on non-edges and contains $\mathcal{PSD}_n$ (by Schur product theorem), **AND** contains both `Horn_H5` (`min_eig(M^2) = 0.0`) and `Wd_330` (`min_eig(M^2) = +3.9949`), while excluding `Wd_3I3A` (`min_eig(M^2) = -2.4058`). Consequently, `Horn_H5 ⊗ P_rk1` (`-0.3044`) and `Wd_330 ⊗ P_rk1` (`-0.0134`) leave $\mathcal{COP}_{2n}$, proving $Q_m^{(2)} \otimes Q_n^{(2)} \not\subseteq \mathcal{COP}_{mn}$.
- **Rank-capped $\mathcal{DNN}_n^{\mathrm{rk}\le k}$:** every rank $\le 2$ $\mathcal{DNN}_n$ matrix is in $\mathcal{CP}_n$ (exact $\alpha(G)$); exact ranks of the Lovász optima are `rk(X_lov(C_5)) = 3`, `rk(X_lov(C_7)) = 3`, `rk(X_lov(Cbar_7)) = 5`.

### 3.3 Full 45-Check Gate v9+ Gauntlet Summary (20 Graphs)

| Family / Cone | `C_5` | `C_7` | `Cbar_7` | `P_6` | `H_8` | Failed | Exact First Failure |
|---|---:|---:|---:|---:|---:|---:|---|
| `CP_n` (exact $\alpha$) | `2.0000` | `3.0000` | `2.0000` | `3.0000` | `3.0000` | `10/45` | `sound_C_5` (`2.00000 < 2.23607`) |
| `PSD_n` ($\vartheta$ baseline) | `2.2361` | `3.3177` | `2.1099` | `3.0000` | `3.3017` | `1/45` | `beats_vartheta_C7` (tie) |
| `S_n^(1.0) = DNN_n` ($\vartheta'$) | `2.2361` | `3.3177` | `2.1099` | `3.0000` | `3.3017` | `1/45` | `beats_vartheta_C7` (tie) |
| `S_n^(0.25)` primal | `2.0000` | `3.0000` | `2.0000` | `3.0000` | `3.0000` | `10/45` | `sound_C_5` (`2.00000 < 2.23607`) |
| `S_n^(0.50)` primal | `2.0000` | `3.0000` | `2.0000` | `3.0000` | `3.0000` | `10/45` | `sound_C_5` (`2.00000 < 2.23607`) |
| `S_n^(0.75)` primal | `2.0529` | `3.0000` | `2.0000` | `3.0000` | `3.0000` | `11/45` | `sound_C_5` (`2.05288 < 2.23607`) |
| `S_n^(1.50)` primal | `2.4511` | `3.7326` | `2.3506` | `3.3481` | `3.7524` | `12/45` | `pin_P6_eq_3` (`3.3481 > 3.0`), `submult_C5^2` (`7.33 > 6.01`)* |
| `S_n^(2.00)` primal | `2.5723` | `3.9858` | `2.4899` | `3.5608` | `4.0252` | `13/45` | `pin_P6_eq_3` (`3.5608 > 3.0`), `submult_C5^2` (`8.97 > 6.62`)* |
| `S_tilde_hat^(0.50)` dual | `2.5279` | `6.3716` | `2.2319` | `5.0000` | `6.2978` | `8/45` | `pin_P6_eq_3` (`5.00000 > 3.00000`) |
| `S_tilde_hat^(1.50)` dual | `2.1518` | `2.7513` | `2.0720` | `2.5874` | `2.7433` | `21/45` | `sound_P_6` (`2.58740 < 3.00000`) |
| `S_tilde_hat^(2.00)` dual | `2.1118` | `2.5224` | `2.0535` | `2.4142` | `2.5171` | `21/45` | `sound_P_6` (`2.41421 < 3.00000`) |
| **`H_n^(1.50)`** (`DNN ∩ S^1.5`) | `2.2361` | **`3.3019`** | `2.1099` | `3.0000` | `3.3017` | **`4/45`** | `polar_C_7_Cbar_7` (`6.96670 < 7.0`), `submult_C7^2`, `C7xCbar7`, `K2xC7` |

*(For `S_n^(1.50)` and `S_n^(2.00)`, the raw script log flags `sound_P_3 (1.98019 vs 2.00000)` due to the `d_i >= 0.02` conditioning floor in the alternating-diagonal routine; exact `P_3 = 2.0` is attained by the rank-1 IS atom, and the genuine mathematical failures are `pin_P6_eq_3`, `pin_C5_eq_sqrt5`, `submult_C5^2`, `submult_C7^2`, `submult_C7xCbar7`, `submult_K2xC7`, `disj_Cbar7+K1`, `cohom_H8_le_C7`, and `beats_vartheta_C7`.)*

---

## 4. Exact Structural Takeaway for Next Chunk

Chunk 3 **permanently closes** the entire family of scalar entrywise Hadamard-power cones ($S_n^{(\alpha)}$, $\hat{S}_n^{(\alpha)}$, $(S_n^{(\alpha)})^*$, $\tilde{S}_n^{(\alpha)}$, $\hat{\tilde{S}}_n^{(\alpha)}$, $Q_n^{(2)}$) for all $\alpha > 0$, AND isolates the exact asymptotic nuance of the FitzGerald–Horn sandwich $\mathcal{CP}_n \subseteq \mathcal{H}_n^{(\alpha)} \subsetneq \mathcal{DNN}_n$ ($\alpha \in (1, 2)$):
- **Open mathematical question worth flagging (`OPEN`):** While $\phi_{\mathcal{H}^{(1.50)}}^{\mathrm{primal}}(G)$ is supermultiplicative (so `3.301886` is **not** a UB on $\Theta(C_7)$, and `I_10_avg` already lifts $\sqrt{\phi(C_7^2)} \ge 3.307789$), its **exact asymptotic limit** $\tilde{\Theta}_{\mathcal{H}^{(1.50)}}(C_7) = \lim_{k\to\infty}\phi_{\mathcal{H}^{(1.50)}}(C_7^{\boxtimes k})^{1/k} \in [\Theta(C_7), \vartheta(C_7)]$ is genuinely well-defined — testing whether `C_7^2` (or `C_7^k`) via $\mathcal{H}_{49}^{(1.50)}$ converges strictly to $\vartheta(C_7)$ or stays below it would clarify whether **primal** $\otimes$-closed cones strictly inside $\mathcal{DNN}_n$ can separate asymptotic limits from $\vartheta$.
- For a **single-letter** matrix UB beating $\vartheta(C_7)$, any surviving cone $\mathcal{C}_n = \mathcal{K}_n^*$ must simultaneously: (1) allow $-1$ on non-edges, (2) lie inside $\mathcal{COP}_n$, (3) satisfy $\mathcal{C}_m \otimes \mathcal{C}_n \subseteq \mathcal{C}_{mn}$, and (4) **exclude** $\mathcal{PSD}_2$'s rank-1 matrix $vv^T$ ($v=[1,-1]^T$) — ruling out all $\mathcal{PSD}$-containing cones and pushing directly toward **non-quadratic / higher-degree $\otimes$-closed `COP` certificates** or **asymmetric non-matrix dual corners**.
