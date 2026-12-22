# Team `Beta-Shifted-Lovasz-And-Vrana` — Chunk 7 Report

**Program:** Beta (Attacking the One Surviving Matrix-Product Escape After Chunk 6's $\mathcal{K}_m^\otimes = \mathcal{PSD}_m \cup \mathcal{NN}_m$ Theorem: Affine Shifted-Lovász $M_G \otimes M_H - J_{mn} \in \mathcal{COP}_{mn}$ & Non-Linear $\otimes$-Closed Shifted Orders $M \succeq_{\mathcal{S}} J_n$)  
**Deliverables:** [script.py](script.py) (`569.26 s`, Python 3.15, exit `0`, **zero warnings under `-B -W error`**) · [results.json](results.json)  
**Constants:** $\vartheta(C_7) = \frac{7s}{s+2} = 3.317667$, $y_{\mathrm{lov}}(C_7) = \frac{7}{s+2} = 1.841166$, $\vartheta(\overline{C_7}) = 2.109916$, $\vartheta(C_5) = \sqrt{5} = 2.236068$, $\vartheta(H_8) = 3.301694$, $\vartheta(G_{27}) = 9.0$ ($s = 2\cos(\pi/7)$).

---

## Executive Summary

| Finding | Tag | Core Certified Result |
|---|---|---|
| **Exact `y_COP^(k)(λ)` vs. Parrilo $\mathcal{K}_{49}^{(1)}$ on $C_7$** | **`EXACT_NUMERICAL` + `PROVED`** | Using a $D_4$-symmetry-reduced Parrilo $\mathcal{K}_{49}^{(1)}$ SDP (`181` vars, `73` ineqs, verified against all $49^3$ unreduced polynomial coefficients to `≥ +1.85e-9` and recovering $\vartheta^{(1)}(C_7^2) = 10.269092$), at $\lambda = 3.30$: $y_{\mathrm{COP}}^{(1)} = 1.873687 < y_{\mathrm{COP,LB}}^{(2)} = 1.886963 < y_{\mathcal{K}^{(1)}}^{(2)} = 1.904365$. Thus **`M(3.30, 1.904365)^{⊗2} - J_{49}` is SDP-certified in $\mathcal{K}_{49}^{(1)} \setminus (\mathcal{PSD}_{49} + \mathcal{NN}_{49})$** (`slack = +4.83e-4`, `min_eig = -0.935136`, $\langle \cdot, X_*^{(2)}\rangle = -0.116916$), while **`y = 1.9000` is NOT in $\mathcal{K}_{49}^{(1)}$** (`t = -0.008086`). |
| **$k = 3$ on $C_7^3$ (`seed_C7_d3_M33.txt` verified)** | **`EXACT_NUMERICAL`** | Across `S_33` (verified 0 conflicts), Hamming-1/2/3 neighbor perturbations, `S_10 × {0}`, tensorized $k=2$ minimizers, and 60-start matrix-free BB-PG + active-set KKT, **no non-factorized 3D ray pushed $y_{\mathrm{COP}}^{(3)}(\lambda)$ above $y_{\mathrm{COP,LB}}^{(2)}(\lambda)$** at any $\lambda \in \{3.26, 3.28, 3.30, 3.31, 3.315\}$ (`k3@y2_lb = +0.001648` at $\lambda = 3.30$, while `y = 1.880` fails at `-0.000474` and `y = 1.873687` matches `k = 2` exactly at `-0.002408`). |
| **Motzkin–Straus Equivalence for $y \ge \lambda$** | **`PROVED`** | For every $y \ge \lambda$, entrywise monotonicity gives $M(\lambda, y)^{\otimes k} - J_{7^k} \ge \lambda^k(I + A_{C_7^{\boxtimes k}}) - J_{7^k}$, so by Motzkin–Straus $M(\lambda, y)^{\otimes k} - J_{7^k} \in \mathcal{COP}_{7^k} \iff \alpha(C_7^{\boxtimes k}) \le \lambda^k$ (verified at $\lambda = 3.30, y = 3.30, 5.00$: exact `+0.089000` on $k=2$, `+0.089000` on $k=3$, and $\mathcal{K}_{49}^{(1)}$ plateau at $3.30^2 - 10.269092 = 0.620913$). |
| **Asymmetric Mixed Products Kill `y = 1.90` (Even Above $y_{\mathcal{K}^{(1)}}$!)** | **`EXACT_NUMERICAL`** | Pairing $M(C_7; 3.30, y_7)$ with **PSD-shifted** $M_{\mathrm{shifted}}(\overline{C_7}; 7/3.30) \succeq J_7$ forces **`y_7 ≥ 1.924353`** (`y_7 = 1.90` fails at `-0.001320`), and pairing with **$M_{\mathrm{lov}}(C_5; \sqrt{5})$** forces **`y_7 ≥ 1.937609`** (`y_7 = 1.90` fails at `-0.001767`, `1.93` fails at `-0.000353`). Above **`y_7 = 1.95`** (e.g. `y_7 = 2.00`), $M(3.30, y_7)$ passes **all** tested products (`C_7^2`, `K_{49}^{(1)}`, `C_7^3`, `C_7 ⊠ C̄_7`, `C_7 ⊠ C_5`, `C_7 ⊠ H_8`, `C_7 ⊠ G_{27}`, `C_7^2 ⊠ C̄_7`). |
| **Goal B — Candidate 1: Entrywise-Power $M^{\circ \alpha} \succeq J_n$** | **`PROVED`** | Exact classification for all $\alpha > 0$: $\phi_\alpha(G) = \vartheta'(G)^{1/\alpha}$, $\otimes$-multiplicative for all $\alpha > 0$; **sound iff $\alpha \le 1$** (proved via Jensen on $w_{ij} = x_i x_j$), strictly looser than $\vartheta$ for $\alpha < 1$, exact Lovász at $\alpha = 1$, **unsound on every graph with $\alpha(G) \ge 2$ for $\alpha > 1$** (e.g. `C_7` at $\alpha = 2$: `1.82145 < 3`). |
| **Goal B — Candidate 2: Diagonal-Scaled $DMD \succeq DJ_nD$ / $DMD \succeq J_n$** | **`PROVED` / `REFUTED`** | $DMD \succeq DJ_nD \iff M \succeq J_n$ identically ($\vartheta$). All 5 normalizations of $DMD \succeq J_n$ (`sum d <= n`, `prod d <= 1`, `sum d^2 <= n`, `sum d >= n`, `prod d >= 1`) are **UNSOUND** (first three fail `K_1+K_2`, `P_3`, `K_{1,3}`, e.g. `prod d <= 1` gives exact $3 \cdot 4^{-1/3} = 1.889882 < 2$ on `K_1+K_2`; last two collapse to `0.0`). |
| **Goal B — Candidate 3: Matrix-Power / Geom-Mean / Log-Matrix** | **`PROVED` / `REFUTED`** | $M^{1/p} \succeq J_n^{1/p}$ is $\otimes$-multiplicative for all $p > 0$; **unsound for $p = 2$** (exact analytical witness on `K_1+K_2`: $\frac{3+2\sqrt{2}}{3} = 1.942809 < 2$, plus `P_3 = 1.86011`, `K_{1,3} = 2.80817`), sound & $\ge \vartheta$ for $p = 0.5$ (`Löwner–Heinz`, `K_1+K_2 = 2.12134`). $M \# J_n \succeq J_n \iff M \succeq J_n$ identically (Schur complement). $\log(M) \succeq \log(J_n + \varepsilon I_n)$ fails $\otimes$-multiplicativity. |
| **Goal B — Candidate 4: Cone-Shift $M - J_n \in \mathcal{PSD}_n + \mathcal{NN}_n$** | **`PROVED` (useless on $C_7$) / `OPEN` (general $\otimes$-closure)** | By conic duality $\phi_{\mathrm{B4}}(G) = \vartheta'(G)$ (Schrijver's number), which equals $\vartheta$ on `C_5` ($\sqrt{5}$), `C_7` ($3.317667$), and `G_27` ($9.000001$) — confirmed directly (`M(3.30, y) - J_7 ∉ PSD_7 + NN_7` for $y = 1.90, 3.30$, `slack = -0.017667`). Direct $\otimes$-closure check gave `0/535` numerical counterexamples across random/boundary pairs (`n = 3, 4, 5`: `75` in `script.py` + `460` in follow-up probes), so general closure of $\{M \ge 0 : M - J \in \mathcal{PSD} + \mathcal{NN}\}$ under $\otimes$ is logged honestly as `OPEN`. |

---

## 1. Goal A1 — `y_COP^(k)(λ)` for $k = 1, 2, 3$ and Exact Parrilo $\mathcal{K}_{49}^{(1)}$ Bounds on $C_7$

### 1.1 $D_4$-Symmetry-Reduced Parrilo $\mathcal{K}_{49}^{(1)}$ Solver (`PROVED` Exactness)
Since $\operatorname{Aut}(C_7^{\boxtimes 2}) = (D_7 \times D_7) \rtimes \mathbb{Z}_2$ (order `392`) is vertex-transitive with stabilizer $\operatorname{Stab}(0,0) = D_4$ (order `8`), Reynolds averaging reduces exact $\mathcal{K}_{49}^{(1)}$ membership of any $\operatorname{Aut}(C_7^{\boxtimes 2})$-invariant matrix $W$ to a single $D_4$-invariant $N \in \mathbb{S}^{49}$ (`181` orbit variables, `73` deduplicated cubic polynomial inequalities from $S_3 \times D_4$ symmetry). Self-tests:
- Unreduced `K_5^{(1)}` on Horn $H_5$: `True` (`slack = -1.60e-7` at `tol = 1e-6`).
- Unreduced `K_7^{(1)}` on $W_d(3.30)$: `False` (`slack = -5.41e-3`).
- `D_4`-reduced `K_{49}^{(1)}` verified against all $49^3$ unreduced polynomial coefficients (`c_1 ≥ +5.998e-8`, `c_2 ≥ +1.849e-9`, `c_3 ≥ +8.885e-9`, `max D_4 err = 0.0`).
- Recovers $\vartheta^{(1)}(C_7^2) = 10.269092$ (`10(I + A_{C_7^2}) - J_{49}` has `slack = -0.269087`).

### 1.2 Full $\lambda$-Sweep Table (`k = 1, 2, 3` + $\mathcal{K}_{49}^{(1)}$ + $X_*^{(2)}$)

| $\lambda$ | $y_{\mathrm{COP}}^{(1)}$ (exact) | `k2@y1` | $y_{\mathrm{COP,LB}}^{(2)}$ | $y_{\mathcal{K}^{(1)}}^{(2)}$ (UB) | `K1` `min_eig` | $\langle \cdot, X_*^{(2)} \rangle$ | `k3@y2_lb` | $y_{\mathrm{COP,LB}}^{(3)}$ | MS `y=λ` (`k1/k2/k3`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `3.260000` | `1.950957` | `-0.009671` | `2.018990` | `2.081084` | `-3.63674` | `-0.37932` | `+0.007875` | `2.018990` | `+0.087 / +0.063 / +0.050` |
| `3.280000` | `1.911647` | `-0.005794` | `1.946892` | `1.983965` | `-2.13800` | `-0.24852` | `+0.004236` | `1.946892` | `+0.093 / +0.076 / +0.069` |
| **`3.300000`** | **`1.873687`** | **`-0.002408`** | **`1.886963`** | **`1.904365`** | **`-0.93514`** | **`-0.11692`** | **`+0.001648`** | **`1.886963`** | **`+0.100 / +0.089 / +0.089`** |
| `3.310000` | `1.855169` | `-0.000900` | `1.859808` | `1.868184` | `-0.39707` | `-0.05082` | `+0.000585` | `1.859808` | `+0.103 / +0.096 / +0.099` |
| `3.315000` | `1.846019` | `-0.000288` | `1.847420` | `1.850664` | `-0.13879` | `-0.01769` | `+0.000178` | `1.847420` | `+0.105 / +0.099 / +0.104` |
| `3.317667` | `1.841166` | `0.000000` | `1.841166` | `1.841166` | `0.00000` | `0.00000` | `0.000000` | `1.841166` | `+0.106 / +0.101 / +0.107` |

**Note on $k = 3$ monotonicity:** When $y > y_{\mathrm{COP}}^{(1)}(\lambda)$, $\min_{x_1 \in \Delta_6} x_1^T M x_1 > 1$, so the factorized ray $x_2 \otimes x_1$ is strictly positive at $y = y_{\mathrm{COP}}^{(2)}(\lambda)$! Thus breaking $k = 3$ above $y_{\mathrm{COP}}^{(2)}(\lambda)$ requires a genuinely *non-factorized* 3D ray. In our deep 60-start follow-up check at $\lambda = 3.30$ (`S_33`, `x_2 ⊗ x_1`, `x_2 ⊗ e_k`, `S_14 × {0,2,4}`/`{0,3}`/`{0,2,5}`, random sparse):
- `y = 1.873687`: `min_Δ342 = -0.002408` (matches `k = 2` exactly via `x_2 ⊗ x_1`)
- `y = 1.880000`: `min_Δ342 = -0.000474`
- `y = 1.886963`: `min_Δ342 = +0.001648`
- `y = 1.895000`: `min_Δ342 = +0.004080`
- `y = 1.900000`: `min_Δ342 = +0.005585`

### 1.3 Deep Sweep at $\lambda = 3.30$ (`k = 2`, $\mathcal{K}_{49}^{(1)}$, `k = 3`)

| $y$ | `k2 min_Δ48` | `in K_{49}^{(1)}?` | `K_{49}^{(1)} slack` | `k3 min_Δ342` | `k3 supp` |
|---:|---:|:---:|---:|---:|---:|
| `1.8872` | `+0.000043` | `False` | `-0.033611` | `+0.001720` | `100` |
| `1.8950` | `+0.001438` | `False` | `-0.017987` | `+0.004080` | `100` |
| `1.9000` | `+0.002324` | `False` | `-0.008086` | `+0.005585` | `100` |
| `1.9100` | `+0.004076` | **`True`** | `+0.011432` | `+0.008573` | `100` |
| `1.9200` | `+0.005803` | **`True`** | `+0.030571` | `+0.011532` | `100` |
| `1.9500` | `+0.010818` | **`True`** | `+0.085678` | `+0.020231` | `100` |
| `2.0000` | `+0.018580` | **`True`** | `+0.169619` | `+0.034074` | `100` |
| `2.2000` | `+0.042660` | **`True`** | `+0.402295` | `+0.072488` | `48` |
| `2.5000` | `+0.059765` | **`True`** | `+0.572114` | `+0.089000` | `33` |
| `3.0000` | `+0.078726` | **`True`** | `+0.620914` | `+0.089000` | `33` |
| `3.3000` | `+0.089000` | **`True`** | `+0.620912` | `+0.089000` | `33` |

*(Gap between $y_{\mathrm{COP,LB}}^{(2)}(3.30)$ and $y_{\mathcal{K}^{(1)}}^{(2)}(3.30)$ is `0.017403`. For $y \ge 3.0$, $\mathcal{K}_{49}^{(1)}$ slack plateaus at exactly $3.30^2 - \vartheta^{(1)}(C_7^2) = 10.89 - 10.269092 = 0.620908$.)*

### 1.4 Motzkin–Straus Identity (`PROVED`)
Since $M(\lambda, y) = \lambda I_7 + y A_{C_7}$ is entrywise nondecreasing in $y$, for every $y \ge \lambda$:
$$M(\lambda, y)^{\otimes k} - J_{7^k} \;\ge\; M(\lambda, \lambda)^{\otimes k} - J_{7^k} = \lambda^k (I_{7^k} + A_{C_7^{\boxtimes k}}) - J_{7^k}.$$
(Verified numerically: exact Kronecker identity error `0.0` on $k=2$; at $\lambda = 3.30$, both $y = 3.30$ and $y = 5.00$ give exact minimum `+0.089000 = 3.30^2/10 - 1`.) By Motzkin–Straus, $M(\lambda, y)^{\otimes k} - J_{7^k} \in \mathcal{COP}_{7^k} \iff \alpha(C_7^{\boxtimes k}) \le \lambda^k$ for all $y \ge \lambda$, so
$$\exists y \ge 0:\; M(\lambda, y)^{\otimes k} - J_{7^k} \in \mathcal{COP}_{7^k}\ \forall k \ge 1 \;\iff\; \Theta(C_7) \le \lambda.$$

---

## 2. Goal A2 — Asymmetric Compensated Shifted Pairs

For $\lambda_7 \in \{3.30, 3.31\}$ and $\lambda_{\overline{C_7}} \in \{7/\lambda_7,\; 7/\lambda_7 + 0.01,\; \sqrt{5}\}$ (all strictly above $\vartheta(\overline{C_7}) = 2.109916$), we constructed the optimal PSD-shifted matrix $M_{\mathrm{shifted}}(\overline{C_7}; \lambda_{\overline{C_7}}) = \lambda_{\overline{C_7}} I_7 + y_2 A_2 + y_3 A_3 \succeq J_7$ maximizing $\min(y_2, y_3)$. (Because $M_{\mathrm{shifted}} \succeq J_7$, its square $M_{\mathrm{shifted}}^{\otimes 2} - J_{49}$ is automatically PSD!)

### 2.1 $C_7 \boxtimes \overline{C_7}$ and $C_7^2 \boxtimes \overline{C_7}$ (`|I| = 21` SA witness verified)

| $\lambda_7$ | $\overline{C_7}$ mode | $\lambda_{\overline{C_7}}$ | $(y_2, y_3)$ | $\lambda_7 \lambda_{\overline{C_7}}$ | `k2@1.90` | **`y_7 req` (comp)** | `k2 MS` | `k3@1.90` | `k3@lam7` |
|---:|---|---:|---|---:|---:|---:|---:|---:|---:|
| **`3.30`** | `exact 7/lam7` | `2.121212` | `(1.6762, 0.7632)` | `7.0000` | **`-0.001320`** | **`1.924353`** | `0.00000` | `+0.002329` | `+0.069296` |
| `3.30` | `7/lam7 + 0.01` | `2.131212` | `(1.6622, 0.7722)` | `7.0330` | `-0.001042` | `1.918955` | `+0.00471` | `+0.002340` | `+0.071977` |
| `3.30` | `sqrt(5)` | `2.236068` | `(1.5153, 0.8667)` | `7.3790` | `+0.001989` | `1.881173` | `+0.05415` | `+0.002324` | `+0.089000` |
| `3.31` | `exact 7/lam7` | `2.114804` | `(1.6852, 0.7574)` | `7.0000` | `0.000000` | `1.877545` | `0.00000` | `+0.007491` | `+0.074063` |
| `3.31` | `7/lam7 + 0.01` | `2.124804` | `(1.6712, 0.7664)` | `7.0331` | `+0.001491` | `1.872928` | `+0.00473` | `+0.007415` | `+0.076756` |
| `3.31` | `sqrt(5)` | `2.236068` | `(1.5153, 0.8667)` | `7.4014` | `+0.004424` | `1.858365` | `+0.05734` | `+0.007384` | `+0.095610` |

### 2.2 $M(C_7; 3.30, y_7) \otimes M_{\mathrm{lov}}(H) - J_{7|H|}$ for $H \in \{C_5, H_8, G_{27}\}$

| Product | Dim | $\lambda_H$ | $\alpha(C_7 \boxtimes H)$ LB | `y1 (1.8737)` | **`y = 1.90`** | `y = 2.00` | `y = 2.50` | `y = 3.30` | `MS (y=λ)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`C_7 ⊠ C_5`** | `35` | `2.236068` | `7` (exact) | `-0.003049` | **`-0.001767`** | `+0.002792` | `+0.014772` | `+0.019756` | `+0.054146` |
| `C_7 ⊠ H_8` | `56` | `3.301694` | `10` | `-0.001874` | `+0.000142` | `+0.007970` | `+0.034466` | `+0.057650` | `+0.089559` |
| `C_7 ⊠ G_{27}` | `189` | `9.000000` | `19` | `+0.000010` | `+0.003253` | `+0.015211` | `+0.051648` | `+0.100000` | `+0.563158` |

**Sharp threshold found in follow-up verification:** for $M(C_7; 3.30, y_7) \otimes M_{\mathrm{lov}}(C_5) - J_{35} \in \mathcal{COP}_{35}$, exact binary search gives **`y_7 ≥ 1.937609`** (failing at `1.93` with `-0.000353`, passing at `1.95` with `+0.000569`). Note the strict ordering at $\lambda = 3.30$:
$$y_{\mathrm{COP}}^{(1)} = 1.873687 \;<\; y_{\mathrm{COP,LB}}^{(2)} = 1.886963 \;<\; y_{\mathcal{K}^{(1)}}^{(2)} = 1.904365 \;<\; y_{C_7 \boxtimes \overline{C_7}} = 1.924353 \;<\; y_{C_7 \boxtimes C_5} = 1.937609.$$
Thus **`y = 1.90` is killed by BOTH $C_7 \boxtimes \overline{C_7}$ and $C_7 \boxtimes C_5$**, even though it passes $C_7^2$ and $C_7^3$ numerically — whereas $y_7 \ge 1.95$ clears **every single** finite check above simultaneously.

---

## 3. Goal B — Testing 4 Candidate Shifted Orders $M \succeq_{\mathcal{S}} J_n$

Calibration baselines (`alphas`, `varthetas`): `K_2: (1, 1.0)`, `K_1+K_2: (2, 2.0)`, `P_3: (2, 2.0)`, `K_{1,3}: (3, 3.0)`, `P_6: (3, 3.0)`, `C_5: (2, 2.2361)`, `C_5^2: (5, 5.0)`, `C_7: (3, 3.3177)`, `Cbar_7: (2, 2.1099)`, `C_7^2: (10, 11.0069)`, `C_7 ⊠ Cbar_7: (7, 7.0)`, `H_8: (3, 3.3017)`, `G_27: (6, 9.0)`.

*(Note on solver tolerance in `results.json`: `P_3` and `K_{1,3}` returned `1.9999972` and `2.9999989` at `CLARABEL` `tol=1e-6`, which tripped the `1e-6` soundness flag in `candidate1_entrywise_power["alpha=1.0"]` solely from solver rounding; exact Lovász values are `2.0` and `3.0`.)*

### 3.1 Candidate 1 — Entrywise-Power Shifted Order $M^{\circ \alpha} \succeq J_n$ (`PROVED`)
Since $(M_1 \otimes M_2)^{\circ \alpha} = M_1^{\circ \alpha} \otimes M_2^{\circ \alpha}$ and $J_n^{\circ \alpha} = J_n$, $\otimes$-multiplicativity holds for all $\alpha > 0$, and setting $B = M^{\circ \alpha}$ gives $\phi_\alpha(G) = \vartheta'(G)^{1/\alpha}$ identically (cross-checked by direct SDP on `K_2, P_6, C_5, C_7` to `< 1e-4`).
- **$0 < \alpha \le 1$ (`PROVED` sound):** For any $x \in \Delta_{n-1}$, $w_{ij} = x_i x_j$ is a probability distribution on $[n]^2$. Convexity of $t \mapsto t^{1/\alpha}$ gives by Jensen:
  $$x^T M x = \mathbb{E}_w[(M_{ij}^\alpha)^{1/\alpha}] \ge (\mathbb{E}_w[M_{ij}^\alpha])^{1/\alpha} = (x^T M^{\circ \alpha} x)^{1/\alpha} \ge 1.$$
  Strictly looser than $\vartheta$ for $\alpha < 1$ (`C_7`: `11.00692` at `0.50`, `4.94816` at `0.75`, `3.31767` at `1.00`).
- **$\alpha > 1$ (`PROVED` unsound):** On $\overline{K_2}$ ($\alpha = 2$), $\lambda^\alpha I_2 \succeq J_2 \implies \phi_\alpha(\overline{K_2}) = 2^{1/\alpha} < 2$. Fails **12/13** graphs at `α = 1.25, 1.50, 2.00` (`C_7`: `2.61015`, `2.22445`, `1.82145 < 3`).

### 3.2 Candidate 2 — Diagonal-Scaled / Sinkhorn Shifted Orders (`PROVED` / `REFUTED`)
- **$DMD \succeq DJ_nD$ (`D ≻ 0` diagonal):** Equivalent to $M \succeq J_n$ identically ($\phi = \vartheta$).
- **$DMD \succeq J_n \iff M \succeq vv^T$ ($v_i = 1/d_i > 0$):** All 5 normalizations are **UNSOUND** (exact on regular graphs, broken on non-regular graphs!):

| Normalization | `K_2 (1)` | `K_1+K_2 (2)` | `P_3 (2)` | `K_{1,3} (3)` | `P_6 (3)` | `C_5 (√5)` | `C_7 (ϑ)` | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `∑ d_i ≤ n` | `1.0000` | **`1.9246`** | **`1.6300`** | **`2.4079`** | `3.0000` | `2.2361` | `3.3177` | **`REFUTED` (unsound)** |
| `∏ d_i ≤ 1` | `1.0000` | **`1.8899`** | **`1.5941`** | **`2.2799`** | `3.0000` | `2.2361` | `3.3177` | **`REFUTED` (exact $3\cdot 4^{-1/3}$ on `K_1+K_2`)** |
| `∑ d_i^2 ≤ n` | `1.0000` | **`1.9428`** | **`1.6670`** | **`2.5006`** | `3.0000` | `2.2361` | `3.3177` | **`REFUTED` (unsound)** |
| `∑ d_i ≥ n` | `0.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` | **`REFUTED` (trivial 0)** |
| `∏ d_i ≥ 1` | `0.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` | **`REFUTED` (trivial 0)** |

### 3.3 Candidate 3 — Matrix-Power / Geometric-Mean / Log-Matrix (`PROVED` / `REFUTED`)
- **$M^{1/p} \succeq J_n^{1/p}$ ($J_n^{1/p} = n^{1/p} u u^T$):** $\otimes$-multiplicative for all $p > 0$, equals $\vartheta(G)$ on every regular graph.
  - **`p = 2` (`M^{1/2} ⪰ J_n^{1/2}`): `REFUTED` (unsound).** Exact analytical counterexample on `K_1 + K_2` ($\alpha = 2$): $M = \lambda \operatorname{diag}(1, J_2)$ satisfies $\sqrt{3}\, u^T M^{-1/2} u = \frac{\sqrt{2}+1}{\sqrt{3\lambda}} \le 1 \iff \lambda \ge \frac{3 + 2\sqrt{2}}{3} = 1.942809 < 2$ (matches optimizer `1.942811` to `1.6e-6`; also `P_3 = 1.86011 < 2`, `K_{1,3} = 2.80817 < 3`).
  - **`p = 0.5` (`M^2 ⪰ J_n^2`):** **`PROVED` sound & $\otimes$-multiplicative** via Löwner–Heinz ($t \mapsto t^{1/2}$ is operator monotone, so $M^2 \succeq J_n^2 \implies M \succeq J_n$), strictly looser than $\vartheta$ (`K_1+K_2 = 2.12134`, `P_3 = 2.21356`, `K_{1,3} = 3.25387`).
- **Operator geometric mean $M \# J_n \succeq J_n$ (`PROVED`):** By Schur complement, $\begin{pmatrix} M & J_n \\ J_n & J_n \end{pmatrix} \succeq 0 \iff M \succeq J_n J_n^+ J_n = J_n$ identically ($\phi = \vartheta$).
- **Log-matrix $\log(M) \succeq \log(J_n + \varepsilon I_n)$ (`REFUTED`):** Fails $\otimes$-multiplicativity (since $\log(J_{nm}+\varepsilon I) \ne \log(J_n+\varepsilon I)\otimes I + I\otimes \log(J_m+\varepsilon I)$); for regular graphs gives $\vartheta(G) + \varepsilon$ (`C_7 = 3.41767` at $\varepsilon = 0.1$, `3.32767` at $\varepsilon = 0.01$; `K_1+K_2 = 1.93728 < 2` at $\varepsilon = 0.01$).

### 3.4 Candidate 4 — Non-PSD Cone-Shift $M - J_n \in \mathcal{PSD}_n + \mathcal{NN}_n$
- **Utility for $\Theta(C_7)$ (`PROVED` closed):** By conic duality, $\phi_{\mathrm{B4}}(G) = \vartheta'(G)$ (Schrijver's number). Since $X_{\mathrm{lov}}(C_5) \in \mathcal{DNN}_5$, $X_{\mathrm{lov}}(C_7) \in \mathcal{DNN}_7$, and $X_{\mathrm{lov}}(G_{27}) \in \mathcal{DNN}_{27}$, we get $\vartheta'(C_5) = \sqrt{5}$, $\vartheta'(C_7) = \vartheta(C_7)$, and $\vartheta'(G_{27}) = 9.000001$ (confirmed directly: `M(3.30, 1.90) - J_7` and `M(3.30, 3.30) - J_7` both fail $\mathcal{PSD}_7 + \mathcal{NN}_7$ with `slack = -0.017667`).
- **General $\otimes$-closure (`OPEN`):** Across `75` random `PSD + NN` pairs (`n = 3, 4, 5`) in `script.py` plus `460` additional boundary/high-variance/rank-2/graph-$\vartheta'$ pairs in follow-up probes (`535` total), **`0/535`** exited $\mathcal{PSD}_{nm} + \mathcal{NN}_{nm}$ or $\mathcal{COP}_{nm}$.

---

## 4. Bottom Line for Chunk 8+

1. **All 4 candidate non-PSD shifted orders fail to beat $\vartheta(C_7)$:** entrywise powers ($\alpha \le 1$ looser, $\alpha > 1$ unsound), diagonal scalings ($\vartheta$ or unsound), matrix-power / geometric-mean / log-matrix ($p \le 1$ looser, $p > 1$ unsound, `#` equals $\vartheta$, $\log$ breaks $\otimes$), and $\mathcal{PSD} + \mathcal{NN}$ shift (equals Schrijver $\vartheta'$, which equals $\vartheta$ on $C_5, C_7, G_{27}$).
2. **Sharp anatomy of the affine shifted-Lovász escape $M(3.30, y)$:**
   - $y = 1.904365$ certifies $M(3.30, y)^{\otimes 2} - J_{49} \in \mathcal{K}_{49}^{(1)} \setminus (\mathcal{PSD}_{49} + \mathcal{NN}_{49})$ (and `k = 3` shows zero non-factorized violations above `1.886963`).
   - Yet **asymmetric mixed products strictly push $y_7$ higher**: $C_7 \boxtimes \overline{C_7}(7/3.30)$ requires `y_7 ≥ 1.924353` and $C_7 \boxtimes C_5(\sqrt{5})$ requires **`y_7 ≥ 1.937609`**, killing `y = 1.90` on both fronts.
   - Any proof of $M(\lambda, y)^{\otimes k} - J_{7^k} \in \mathcal{COP}_{7^k}$ for **all** $k$ with $\lambda < \vartheta(C_7)$ still reduces to proving $\Theta(C_7) \le \lambda$ (and for $y \ge \lambda$, Motzkin–Straus makes it *identically* $\alpha(C_7^{\boxtimes k}) \le \lambda^k$).
