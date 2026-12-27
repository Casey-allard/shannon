# Move 88 Proof Note — Exact `CP_7` Obstruction, `K(u_1)`-Gram Cone Hierarchy, and Fixed `k = 1, 2` `Track M` Scaling Through $C_7^8$ (`5.76M`)

_100% Wiles proof-by-contradiction program attacking $\Theta(C_7) < \vartheta(C_7)$ via Seam `S6` (`Track M`)._

## Ground-Truth Corridor (Unchanged)

$$3.258840066218353 \le 3.2588407547461085 \le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$$

---

## Theorem 88-1a — Exact Zero-Float $\mathbb{Q}(c)$ `CP_7` Obstruction & $\mathbb{Q}(\sqrt{5})$ `C_5` Realization Contrast

Let $c = 2\cos(\pi/7)$ with minimal polynomial $c^3 - c^2 - 2c + 1 = 0$, $u_1 = 1/c = 2 + c - c^2$, and $\vartheta_7 = 7/(1 + 2u_1) = -1 + 6c - 2c^2$. Let $H_\vartheta(C_7)$ be the $7 \times 7$ symmetric circulant Gram matrix with first row
$$(H_\vartheta)_{0, d} = \frac{1 + u_1 \cdot 2\cos(6\pi d/7)}{49}, \qquad d \in \mathbb{Z}_7.$$

1. **Exact Lovász properties (zero-float $\mathbb{Q}(c)$):** $\langle J, H_\vartheta \rangle = 1$, $\mathrm{tr}(H_\vartheta) = 1/\vartheta_7 = 0.30141661$, edge leakage $L_{\mathrm{edge}}(H_\vartheta) = 2\sum_y (H_\vartheta)_{y, y+1} = 0$, off-edge entries strictly positive ($(H_\vartheta)_{0,2}/(H_\vartheta)_{0,0} = 0.801938$, $(H_\vartheta)_{0,3}/(H_\vartheta)_{0,0} = 0.356896$), exact DFT spectrum $\{1/7, 0, 0, u_1/7, u_1/7, 0, 0\}$ (PSD, rank $3$).
2. **Exact rank-3 annihilator:** $(A(C_7) + cI) H_\vartheta = \frac{2+c}{49} J$ identically on all $49$ entries in $\mathbb{Q}(c)$, confirming $\mathrm{im}(H_\vartheta) \subseteq \mathrm{span}\{\mathbf{1}\} \oplus \ker(A(C_7) + cI)$ (dimension $3$).
3. **Exact `CP_7` obstruction ($H_\vartheta(C_7) \notin \mathrm{CP}_7$):** All $\binom{7}{3} = 35$ $3 \times 3$ submatrices of columns $\{0, 1, 2\}$ of $H_\vartheta(C_7)$ have strictly nonzero exact determinant in $\mathbb{Q}(c)$ (certified on rational bracket $c \in [1.801937735804838, 1.801937735804839]$, $\min|\det|_{\mathrm{lo}} = 1.017 \times 10^{-5}$). Thus every nonzero $b \in \mathrm{im}(H_\vartheta)$ vanishes on at most $2$ vertices, forcing $|\mathrm{supp}(b)| \ge 5$. Conversely, any decomposition $H_\vartheta = \sum_t b_t b_t^\top$ with $b_t \ge 0$ forces $b_t \in \mathrm{im}(H_\vartheta)$ and $(b_t)_y (b_t)_{y+1} = 0$ (so $\mathrm{supp}(b_t)$ is an independent set of $C_7$), hence $|\mathrm{supp}(b_t)| \le \alpha(C_7) = 3$. Contradiction: $5 \le |\mathrm{supp}(b_t)| \le 3$.
4. **Exact AM-GM obstruction for $K(u_1)$ ($K(u_1) \notin \mathrm{CP}_7$):** Since $C_7$ is triangle-free, any CP decomposition $K(u_1) = \sum_t b_t b_t^\top$ ($b_t \ge 0$) has $|\mathrm{supp}(b_t)| \le 2$; summing $(b_t)_i^2 + (b_t)_j^2 \ge 2(b_t)_i (b_t)_j$ gives $7 = \mathrm{tr}(K(u_1)) \ge 2 \cdot 7 u_1 = 14 u_1$, contradicting $2 u_1 - 1 > 0$ in exact $\mathbb{Q}(c)$.
5. **Why pure `DNN_7` fails (`Bucket 10`):** Every feasible $p \in \Delta(\mathbb{Z}_7^d)$ yields a $7^k \times 7^k$ Gram matrix $G_{y,y'} = p_y^\top K(u_1)^{\otimes (d-k)} p_{y'}$ satisfying $G \ge 0$ and $G \succeq \vartheta_7^{-(d-k)} m m^\top$. Setting $H_d = \vartheta_7^{d-k} G_d$ gives $H_d \in \mathcal{K}_{d-k}(C_7^{\boxtimes k}) \subseteq \mathrm{DNN}_{7^k}$. Because $H_\vartheta(C_7^{\boxtimes k}) \in \mathrm{DNN}_{7^k}$ (`Bucket 10`: $\vartheta'(C_7^{\boxtimes k}) = \vartheta_7^k$), pure `PSD + NN` gives the vacuous bound $\Psi_{d,k} \le \vartheta_7^d$. Any strict gap must come from the nested $K(u_1)$-factorizable cone hierarchy $\mathrm{CP}_7 = \mathcal{K}_0 \subsetneq \mathcal{K}_1 \subseteq \mathcal{K}_2 \subseteq \cdots \subseteq \mathrm{DNN}_7$.
6. **Exact $\mathbb{Q}(\sqrt{5})$ $C_5$ contrast:** Similarly $H_\vartheta(C_5) \notin \mathrm{CP}_5$ (`10/10` $3\times 3$ minors nonsingular: $3 \le |\mathrm{supp}(b)| \le 2$) and $K(u_1(C_5)) \notin \mathrm{CP}_5$ ($2 u_1(C_5) > 1$). However, the $I_5$ permutation $P$ ($y \mapsto 2y \bmod 5$) satisfies $\frac{\sqrt{5}}{25} P^\top K(u_1(C_5)) P = H_\vartheta(C_5)$ identically in $\mathbb{Q}(\sqrt{5})$ (`0` residual on all $25$ entries), so $H_\vartheta(C_5) \in \mathcal{K}_1(C_5)$ already at $d = 2$!

---

## Theorem 88-1b — Exact $\mathbb{Q}(c)$ Gram Matrix $H_2$ of Move 87's 13-Point Sheared Wave

For Move 87's exact 13-point sheared wave $p^*$ (`ISO_7` + `WAVE_6`, $\Psi_{2,1}(C_7) = 7 + \vartheta_7 = 6 + 6c - 2c^2 = 10.3176672074$, $L_1(2) = \Psi_{2,1}/\vartheta_7 = 1 + 7/\vartheta_7 = 1 + \vartheta(\overline{C}_7) = 3.1099162642$):

- Exact Gram identity $\langle K(1), G_2 \rangle = 1/(7 + \vartheta_7)$ holds identically in $\mathbb{Q}(c)$ (`0` residual).
- **Exact uniform marginal:** $S_{\mathrm{marg}}(H_2) = \mathbf{1}^\top H_2 \mathbf{1} - 1 = 0$ identically in $\mathbb{Q}(c)$ (`["0", "0", "0"]`).
- $\mathrm{tr}(H_2) = 0.31241417$, $L_{\mathrm{edge}}(H_2) = 0.00913790$, $\mathrm{tr}(H_2) + L_{\mathrm{edge}}(H_2) = 1/L_1(2)$ exact in $\mathbb{Q}(c)$.
- Circulant-averaged Frobenius distance to $H_\vartheta(C_7)$: $\|H_2^{\mathrm{circ}} - H_\vartheta(C_7)\|_F = 0.00698532$ (ratios `d2/d0 = 0.743505`, `d3/d0 = 0.342310`).
- **Non-uniqueness at `(2, 1)`:** Both `m88a` (`rand_37`) and `m88b` (`rand_11`) achieve the exact same $L_1(2) = 3.1099162642$ with $S_{\mathrm{marg}} = 0$ but different Gram matrices (`tr = 0.302009 / 0.304421`, `L_edge = 0.019543 / 0.017131`, `frob = 0.009457 / 0.008168`).

---

## Theorem 88-2a & 88-2b — Fixed `k = 1` and `k = 2` `Track M` Scaling Through $C_7^8$ (`5.76M` States)

Zero-matmul C99 OpenMP engine on `wick` (32c CPU, `330.991s` total, `WICK_CLEAN`, `max_gram_id_err = 1.39e-17`, `max_mono_viol_k1 = -7.7e-10`, `max_mono_viol_k2 = 0.0`, `max_supermult_viol = -1.0`, `min_S_marg = -1.22e-15`).

### Fixed `k = 1`, `s_hi = 1.0` (`L_1(d) = \Psi_{d,1} / \vartheta_7^{d-1}`, `H_\vartheta` has `tr = 0.301417, L_edge = 0, frob = 0, d2/d0 = 0.80194, d3/d0 = 0.35690`)

| $d$ | $N = 7^d$ | $\Psi_{d,1}$ | $L_1(d)$ | $\mathrm{tr}(H_d)$ | $L_{\mathrm{edge}}(H_d)$ | $S_{\mathrm{marg}}(H_d)$ | $\|H_d^{\mathrm{circ}} - H_\vartheta\|_F$ | `d2/d0` | `d3/d0` | Winning Seed |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 7 | 3.0000 | 3.00000000 | 0.294920 | 0.038414 | 0.000000 | 0.014953 | 0.75350 | 0.37675 | `rand_26` |
| 2 | 49 | 10.3177 | 3.10991626 | 0.304421 | 0.017131 | 0.000000 | 0.008168 | 0.75369 | 0.36064 | `rand_11` |
| 3 | 343 | 34.5076 | 3.13507944 | 0.308011 | 0.010961 | 0.001464 | 0.007026 | 0.75010 | 0.35781 | `rand_190` |
| 4 | 2,401 | 115.9695 | **3.17574292** | 0.306311 | 0.008576 | 0.001688 | **0.005119** | 0.76420 | 0.35689 | `I108_ax3` |
| 5 | 16,807 | 384.7483 | 3.17574390 | 0.306319 | 0.008568 | 0.001689 | 0.005120 | 0.76417 | 0.35689 | `mono_lift` |
| 6 | 117,649 | 1,276.4670 | 3.17574393 | 0.306321 | 0.008566 | 0.001690 | 0.005120 | 0.76417 | 0.35688 | `mono_lift` |
| 7 | 823,543 | 4,234.8926 | 3.17574393 | 0.306321 | 0.008566 | 0.001690 | 0.005120 | 0.76417 | 0.35688 | `mono_lift` |
| 8 | 5,764,801 | 14,049.9642 | **3.17574393** | 0.306321 | 0.008566 | 0.001690 | 0.005120 | 0.76417 | 0.35688 | `mono_lift` |

*(At `s_hi = 1/phi`, `k = 1`, `d = 1..6`: `L_1 = [3.23606798, 3.26429330, 3.26429330, 3.27353252, 3.27417731, 3.27454628]`.)*

### Fixed `k = 2`, `s_hi = 1.0` (`L_2(d) = (\Psi_{d,2} / \vartheta_7^{d-2})^{1/2}`)

| $d$ | $N = 7^d$ | $\Psi_{d,2}$ | $L_2(d)$ | Ratio vs $10 \cdot \vartheta_7^{d-2}$ | Winning Seed |
|---:|---:|---:|---:|---:|---|
| 2 | 49 | 10.0000 | 3.16227766 | 1.00000 | `raw_I10` |
| 3 | 343 | 33.1767 | 3.16227766 | 1.00000 | `pert_I33_15` |
| 4 | 2,401 | 111.5402 | 3.18333966 | 1.01337 | `I108_p2_3` |
| 5 | 16,807 | 372.9492 | **3.19577060** | 1.02129 | `I367_p0_4` |
| 6 | 117,649 | 1,237.3213 | 3.19577061 | 1.02129 | `mono_lift` |
| 7 | 823,543 | 4,105.0202 | 3.19577061 | 1.02129 | `mono_lift` |
| 8 | 5,764,801 | 13,619.0909 | **3.19577061** | 1.02129 | `mono_lift` |

---

## Honest Assessment & Wiles-Program Implication

1. **Exact `d = 4`/`d = 5` basins lock strictly below $\Theta(C_7)$ lower bound and $\vartheta_7$:**
   - $L_1(8) = 3.17574393$ sits `0.083097` below the $C_{23}$ lower bound `3.258841` and **`0.141923` below $\vartheta_7$**, with edge leakage saturating at $L_{\mathrm{edge}} = 0.008566$ and Frobenius distance saturating at `0.005120` (while `d3/d0 = 0.35688` matches $H_\vartheta$'s `0.35690` to $1.6 \times 10^{-5}$ and `S_marg` pays `+0.001690`!).
   - $L_2(8) = 3.19577061$ sits `0.121897` below $\vartheta_7$, **beating $L_1(8)$ by `+0.020027`**.
2. **Crucial caveat (nonconvex lower bounds on $\Psi_{d,k}$):** Multi-start minimization of the indefinite quadratic $p^\top M_{d,k} p$ on $\Delta(\mathbb{Z}_7^d)$ certifies *lower* bounds on $\Psi_{d,k}$ (not upper bounds). The `d = 4` `I108_ax3` basin (`3.175744`) and `d = 5` `I367_p0_4` basin (`3.195771`) beat all tested `I_{1120}, I_{3686}, I_{12143}` and random starts through `d = 8` (`5.76M`), showing **no empirical collapse of $H_d \to H_\vartheta(C_7)$**.
3. **Why `Track M` (`S6`) remains alive — and the exact next question:** Proving a **positive separation** $\inf_{d \ge 1} \inf_{H \in \mathcal{K}_{d-1}(C_7),\, \langle J, H \rangle = 1} L_{\mathrm{edge}}(H) > 0$ (or equivalently $\sup_d L_1(d) < \vartheta_7$, or directly separating $\overline{\bigcup_d \mathcal{K}_{d-1}(C_7)}$ from $H_\vartheta(C_7)$) would be an immediate **Wiles contradiction** via `M_{d,1}`! Specifically, we already proved $H_\vartheta(C_7) \notin \mathcal{K}_0 = \mathrm{CP}_7$ (`Thm 88-1a`); the natural Move 89 question is a **dual linear separator** for $\mathcal{K}_1(C_7)$ and $\mathcal{K}_2(C_7)$ — i.e., **proving** $H_\vartheta(C_7) \notin \mathcal{K}_1(C_7)$ (via exact dual certificate on $M_{2,1}$!) and testing whether $\mathcal{K}_{d-1}(C_7)$ stays strictly bounded away from $H_\vartheta(C_7)$ in the exact dual cone!
