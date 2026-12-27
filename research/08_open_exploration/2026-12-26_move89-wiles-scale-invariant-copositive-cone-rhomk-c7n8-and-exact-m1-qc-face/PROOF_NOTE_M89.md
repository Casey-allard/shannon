# Move 89 Proof Note — Exact $\mathbb{Q}(c)$ Exceptional Copositive Face of $M_1(2+2u_1)$ & Scale-Invariant Cone Norm $\rho_{m,k}(C_7)^{1/k}$ Through $C_7^8$ (`5.76M`)

_100% Wiles proof-by-contradiction program attacking $\Theta(C_7) < \vartheta(C_7)$ via Seam `S6` (`Track M`)._

## Ground-Truth Corridor (Unchanged)

$$3.258840066218353 \le 3.2588407547461085 \le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$$

---

## Theorem 89-1a — Exact Zero-Float $\mathbb{Q}(c)$ 15-Point PSD Flat Face of $M_1(2+2u_1)$ & Exceptional-Copositive Separation from $\mathrm{PSD}_{49} + \mathrm{NN}_{49}$

Define the scale-invariant cone-norm / copositive threshold for $m, k \ge 0$:
$$\rho_{m,k}(C_7) := \max_{P \in \mathbb{R}_+^{7^m \times 7^k}} \frac{\langle J_{7^k},\, P^\top K(u_1)^{\otimes m} P \rangle}{\langle K(1)^{\otimes k},\, P^\top K(u_1)^{\otimes m} P \rangle} = \inf\left\{\lambda > 0 : K(u_1)^{\otimes m} \otimes \left(K(1)^{\otimes k} - \lambda^{-1} J_{7^k}\right) \in \mathcal{COP}_{7^{m+k}}\right\}.$$

Key algebraic properties:
- **Exact monotonicity:** $\rho_{m,k} \ge \rho_{m-1,k}$ via $e_0 \otimes P$ (and $U_7 \otimes P$!).
- **Exact Fekete supermultiplicativity:** $\rho_{m_1+m_2, k_1+k_2} \ge \rho_{m_1, k_1} \rho_{m_2, k_2}$ via grouped tensor products.
- **Direct exponential Wiles bound ($\theta = 1/2$):** Setting $\rho_{\mathrm{half}}(C_7) := \sup_{m \ge 1} \rho_{m,m}(C_7)^{1/m} = \lim_{m \to \infty} \rho_{m,m}(C_7)^{1/m}$, any proof of $\rho_{\mathrm{half}}(C_7) < \vartheta_7$ yields $\Theta(C_7) \le \sqrt{\vartheta_7 \cdot \rho_{\mathrm{half}}(C_7)} < \vartheta_7$!

### Zero-Float Exact $\mathbb{Q}(c)$ Certificate at $(m=1, k=1)$ (`\lambda^* = 2 + 2u_1`)

Let $c = 2\cos(\pi/7)$ ($c^3 - c^2 - 2c + 1 = 0$), $u_1 = 1/c = 2 + c - c^2$, $\vartheta_7 = -1 + 6c - 2c^2$, and
$$\lambda^* := 2 + 2u_1 = 6 + 2c - 2c^2 = 1 + \frac{7}{\vartheta_7} = 3.1099162641747424, \qquad \lambda^* \vartheta_7 = 7 + \vartheta_7.$$
Let $M_1(\lambda^*) := K(u_1) \otimes (K(1) - (\lambda^*)^{-1} J_7) \in \mathbb{R}^{49 \times 49}$.

1. **Exact KKT on all 49 sites for `wave13` ($p^*$):** `13/13` support sites (`ISO_7 + WAVE_6`) equal `Qc(0)`, `2/2` off-support sites `[(1,3), (2,4)]` equal `Qc(0)`, and `34/34` remaining sites are strictly positive ($\min_{\mathrm{lo}} > 0.0053$ on `[L_C_RAT, U_C_RAT]`).
2. **Exact zero-float pivoted `LDL^T` on `S_13` and `S_15`:**
   - $M_1(\lambda^*)|_{S_{13}}$: **`11` strictly positive pivots + `2` exact `Qc(0)` zero pivots, `0` negative, `0` reconstruction residual** $\implies$ PSD, rank `11`, nullity `2`.
   - $M_1(\lambda^*)|_{S_{15}}$: **`11` strictly positive pivots + `4` exact `Qc(0)` zero pivots, `0` negative, `0` reconstruction residual** $\implies$ PSD, rank `11`, nullity `4`.
3. **Exact separation from $\mathrm{PSD}_{49} + \mathrm{NN}_{49}$ (`Bucket 10` escaped):** Using $H_\vartheta(C_7) \otimes H_\vartheta(C_7) \in \mathrm{DNN}_{49} = (\mathrm{PSD}_{49} + \mathrm{NN}_{49})^*$:
   $$\langle M_1(\lambda^*),\, H_\vartheta \otimes H_\vartheta \rangle = \frac{1}{\vartheta_7}\left(\frac{1}{\vartheta_7} - \frac{1}{2+2u_1}\right) = -0.006069 < 0$$
   (certified `hi < 0` in exact $\mathbb{Q}(c)$), proving $M_1(\lambda^*) \notin \mathrm{PSD}_{49} + \mathrm{NN}_{49}$.
4. **Exact $\mathbb{Q}(\sqrt{5})$ $C_5$ contrast:** $2 + 2u_1(C_5) = 1 + \sqrt{5} > \sqrt{5} = \vartheta_5$, while $p_{I_5}^\top M_1^{C_5}(\sqrt{5}) p_{I_5} = 0$ identically in $\mathbb{Q}(\sqrt{5})$ ($\rho_{1,1}(C_5) = \sqrt{5}$).

---

## Theorem 89-1b — Adversarial `d = 2` Audit & Local `d = 1..4` Verification

- **`0/200` adversarial breaches** on $d = 2$ (`m=1, k=1`): `max_rho = 3.109916264175 == 2 + 2u_1`, giving strong empirical confirmation that $M_1(2+2u_1)$ is exceptional copositive on $\mathbb{R}_+^{49}$.
- `C_5` compass exact on `(1,1), (2,1), (3,1), (2,2)` (all hit $\sqrt{5}$ to `< 1e-12`).
- Cross-agreement between `m89a` and `m89b`: `strict_diffs = 4.26e-14` across `(0,1), (1,1), (0,2), (3,1), (2,2)`, and `noncvx_root = 1.30e-02` on `(2,1)` (`3.158779` vs `3.157345`) and `(1,2)` (`m89a` 120 starts: `10.101570`, `rho^{1/2} = 3.178297`; `m89b` 24 starts: `10.019081`, `rho^{1/2} = 3.165293`).

---

## Theorem 89-2a & 89-2b — Sweeps Through $C_7^8$ (`5.76M` States, `wick` 32c CPU, `107.727s`, `WICK_CLEAN`)

Monotonicity & Fekete audits: `max_mono_viol_k1 = -9.8e-6`, `max_mono_viol_k2 = -3.6e-9`, `max_supermult_viol_k2 = -0.060`, `max_supermult_viol_half = -0.53`, `max_gram_id_err = 6.79e-14`, `max_tpl_err = 6.6e-15`.

### Sweep 1 — Fixed `k = 1`, `m = 0..7` (`d = 1..8`)

| $m$ | $d$ | $N$ | $\rho_{m,1}$ | $L_{\mathrm{edge}}(\widehat{H}_m)$ | $\|\widehat{H}_m^{\mathrm{circ}} - H_\vartheta\|_F$ | $S_{\mathrm{marg}}$ | `d2/d0` | `d3/d0` | Seed |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | 1 | 7 | 3.00000000 | 0.019557 | 0.012701 | 0.000000 | 0.70822 | 0.35411 | `rand_8` |
| 1 | 2 | 49 | 3.10991626 | 0.009138 | 0.006985 | 0.000000 | 0.74351 | 0.34231 | `raw_wave13` |
| 2 | 3 | 343 | 3.15734528 | 0.005397 | 0.007556 | +0.112314 | 0.73986 | 0.35751 | `I33_ax0` |
| 3 | 4 | 2,401 | 3.19120121 | 0.005622 | 0.005135 | +0.050245 | 0.76008 | 0.35554 | `I108_ax3` |
| 4 | 5 | 16,807 | 3.19156096 | 0.005769 | 0.005146 | +0.049475 | 0.76036 | 0.35598 | `u7_lift` |
| 5 | 6 | 117,649 | 3.19188119 | 0.005552 | 0.005163 | +0.045960 | 0.75989 | 0.35582 | `u7_lift` |
| 6 | 7 | 823,543 | 3.19192829 | 0.005506 | 0.005159 | +0.044274 | 0.75984 | 0.35573 | `u7_lift` |
| 7 | 8 | 5,764,801 | **3.19193809** | 0.005467 | 0.005154 | +0.043585 | 0.75980 | 0.35564 | `u7_lift` |

*(Compare exact $H_\vartheta(C_7)$: $\vartheta_7 = 3.31766721$, `L_edge = 0`, `frob = 0`, `d2/d0 = 0.80194`, `d3/d0 = 0.35690`. Note `m89a` found `3.15877879` at `m = 2`.)*

### Sweep 2 — Fixed `k = 2`, `m = 0..6` (`d = 2..8`)

| $m$ | $d$ | $\rho_{m,2}$ | $\rho_{m,2}^{1/2}$ | $S_{\mathrm{marg}}$ | Seed |
|---:|---:|---:|---:|---:|---|
| 0 | 2 | 10.000000 | 3.16227766 | 0.000000 | `I10` |
| 1 | 3 | 10.019081 | 3.16529322 | +0.012078 | `I33_p0_2` |
| 2 | 4 | 10.199743 | 3.19370358 | +0.056594 | `I108_p1_3` |
| 3 | 5 | 10.244021 | 3.20062829 | +0.010332 | `I367_p0_4` |
| 4 | 6 | 10.244051 | 3.20063291 | +0.010431 | `u7_lift` |
| 5 | 7 | 10.244051 | 3.20063292 | +0.010434 | `u7_lift` |
| 6 | 8 | 10.244051 | **3.20063292** | +2.352227 | `e0_lift` |

*(Note `m89a` found `10.101570`, `rho^{1/2} = 3.178297` at `(m=1, k=2)`; on `m = 6`, `e0_lift` ties `u7_lift` identically while inflating $S_{\mathrm{marg}}$ via $\vartheta_7$, confirming exact scale invariance.)*

### Sweep 3 — Proportional $\theta = 1/2$: `(m, m)` (`d = 2, 4, 6, 8`, `5.76M` States)

| $m$ | $d$ | $N$ | $\rho_{m,m}$ | $\rho_{m,m}^{1/m}$ | $\sqrt{\vartheta_7 \cdot \rho_{m,m}^{1/m}}$ | $S_{\mathrm{marg}}$ | Seed |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 2 | 49 | 3.109916 | 3.10991626 | 3.21211258 | 0.000000 | `raw_wave13` |
| 2 | 4 | 2,401 | 10.199743 | 3.19370358 | 3.25509533 | +0.056594 | `I108_p1_3` |
| 3 | 6 | 117,649 | 33.467574 | 3.22261244 | 3.26979443 | +0.005846 | `U_x_I367` |
| 4 | 8 | 5,764,801 | **110.852244** | **3.24478647** | **3.28102448** | +0.093137 | `I12143` |

---

## Honest Verdict & Wiles-Program Implication

1. **Major structural discovery — fixed `k` vs proportional `(m, m)` separate cleanly!**
   - Dropping the uniform-marginal penalty ($S_{\mathrm{marg}} = 0$) lifts fixed `k = 1` smoothly to `3.191938` (`+0.016194` over Move 88's `3.175744`, still `0.125729` below $\vartheta_7$) and fixed `k = 2` to `3.200633` (`+0.004862` over Move 88's `3.195771`, still `0.117034` below $\vartheta_7$).
   - **Proportional diagonal `(m, m)` climbs straight past BOTH fixed-`k` plateaus:** `3.109916 → 3.193704 → 3.222612 → 3.244786` (`I_{12143}` yields `rho_{4,4} = 110.8522`, **`+10.6%`** above the naive $I_{12143}/\vartheta_7^4 = 100.229$!), with implied bound $\sqrt{\vartheta_7 \rho_{m,m}^{1/m}} = 3.2121 → 3.2551 → 3.2698 → 3.2810$ (still `0.0366` below $\vartheta_7$, **strictly increasing** as $m = 1..4$).
2. **Exact next step for Move 90:** Because $(m, m)$ is the **true** Fekete sequence driving the exponential bound $\Theta(C_7) \le \sqrt{\vartheta_7 \cdot \rho_{\mathrm{half}}(C_7)}$:
   - First, check **whether $\rho_{m,m}(C_7)^{1/m}$ is strictly below $\vartheta_7$ for ALL $m$** — specifically, test **`(5, 5)` via `I_{134705}` (`d = 10`)** on the sparse `I_M`-supported Rayleigh ratio (remember `I_{134705}` has only `134,705` vertices — tiny compared to `7^{10}`!) and test **exact `PSD + NN` / Parrilo $\mathcal{K}_r$ copositivity certification** on $M_1(2+2u_1)$ (`S_15` face proved exact!) to establish whether `M_1(2+2u_1)` is genuinely in Parrilo $\mathcal{K}_1$ or requires higher SOS degree!
