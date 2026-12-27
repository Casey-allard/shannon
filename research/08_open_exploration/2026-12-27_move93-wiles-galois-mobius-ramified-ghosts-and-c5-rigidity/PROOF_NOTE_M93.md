# Move 93 Proof Note — Non-Relaxation Wiles Contradiction: Möbius–Galois Algebra, $\Delta(\mathbb{Z}_7)$ Threshold, $K(u_2)\!\leftrightarrow\!K(u_1)$ & Ramified/Inert Ghosts Through $C_7^8$, and Exhaustive $C_5^4$ Rigidity

**Status:** Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**. This move makes **zero** claim of closing $\Theta(C_7)$ — it advances the non-relaxation Wiles contradiction program (`0` SDPs, `0` LPs, `0` Parrilo, `0` RLT, `0` `cvxpy`/`scipy`/`np.linalg`, `0` product-matrix operations, `23,637` AST nodes / `0` violations) by proving exact algebraic theorems, executing the first $d=1..8$ (`5.76M` vertices) dual-domain Galois/ghost census, and **permanently resolving** $C_5^4$ full-character rigidity via a zero-truncation exhaustive classification.

---

## 1. Prior-Art Attribution (What Is Prior vs. New in Move 93)

- **Prior art (NOT claimed as new here):**
  - Ramified-$(7)$ identity $K(u_1) \equiv 3\Delta \pmod{\mathfrak{p}_7}$, inert-$(2)$ $\mathbb{F}_8$ norm divisibility ($8 \mid W_I(x)$), and physical Galois norm $W_I(x) = \mathcal{N}_{\mathbb{Q}(u)/\mathbb{Q}}(v_1(x)-1) \in \mathbb{Z}\setminus\{0\}$: first noted in `stage17/round1/cyclotomic_r1.md` and `c7_frontier_v2/seminar2/wave_harmonics_pos1.md`.
  - Pointwise potential variance bound $\operatorname{Var}_x(v_1(x)) \le \rho(1 - \rho)$: `c7_new_math` Cycle 3.
  - Raw algebraic-norm AM–GM decay $0.240461^d$: Bucket 50 (`docs/OBSTRUCTION_MATRIX.json`).
- **NEW in Move 93:**
  1. `Thm 93-1a`: Exact Möbius–Galois identity $(1+2z)^3 P_u(-z/(1+2z)) = Z(C_7, z)$ (+ $C_5$ analogue) and exact zero-float `Fraction` Sturm-chain proof of strict real-negativity for all `5/5` roots of $Z(C_5^2, z)$ and all `10/10` roots of $Z(C_7^2, z)$ (despite an explicit $K_{1,4}$ claw).
  2. `Thm 93-1b`: Exact $\mathbb{Q}(s)$ 1D $\Delta(\mathbb{Z}_7)$ extremal threshold $\tau_7 = \lambda_1^{(2)}/\lambda_0^{(2)} = 0.6920214716300956\dots$ (uniquely attained by the 7 cyclic shifts of $q^* = (1, u_2, 0,0,0,0, u_2)/(1+2u_2)$), exact linear lower envelope $\Phi_7(a) = (a-\tau_7)/(1-\tau_7)$ on $[\tau_7, 1]$, and $\Delta(\mathbb{Z}_5)$ threshold $\tau_5 = 1/\varphi = 0.618033988750$.
  3. `Thm 93-1c`: Exact $\mathbb{F}_7$-rank `5` and $\mathbb{F}_8$-rank `5` (NOT invertible!) verification of $K(3)$ and $K(\alpha)$, exact $\mathbb{Z}[u]$ norm verification on $C_7^{1..3}$, and explicit non-relaxation kill ledger (magnetic circulant inertia `5.8677`, Alon–Tarsi $\chi_f(\overline{C_7}) = 3.5$, raw product-formula ratio `2.6039^d`).
  4. `Thm 93-1d`: Exact $C_5^4$ linear subspace census (`108/108` independent 2-dim subspaces out of $[4,2]_5 = 806$ have `min_dual_sz = 2`) and certified $C_5^6$ linear 125-IS $M = [[2,3,0],[0,2,4],[3,2,3]]$ (`7,750` conflict-free pairs, `min_dual_sz = 3`, `1`-vertex rigid, `0` 2-vertex adj swaps).
  5. `Thm 93-2a`: First $d = 1..8$ (`5,764,801` vertices, `0.174s` on 32c `wick`) dual-domain Galois measurement (`K(u_2)` negative cancellation, `k_3 = 1` dominance, `~50%` `2\xi` Galois-2 law, `K(u_3)` spectrum, $D_2(p_I \| \mathrm{Unif})/d$, and exact `uint8`/bitshift+XOR ramified-7 & inert-2 $\mathbb{F}_8$ ghost densities + `C_5` `100%` ghost controls).
  6. `Thm 93-2b`: First **100% zero-truncation exhaustive classification** of $C_5^4$ (`raw_S0 = 671,138`, `14,224` canonical orbits, `trunc = 0`, `19.02s` on 32c `wick`): **proves** slice-fibered rigidity (`p1_nonfib_sols = 0`), and **REFUTES** global full-character rigidity ($\max_{\xi \ne 0}|F_I(\xi)| = 25$) via `2,330` switched 25-ISs reaching exact `max|F| = 15.0` (`|F|^2/M^2 = 0.3600 < 0.3696` of $C_7^8$!), while still obeying $v_1 \equiv 1$ everywhere.

---

## 2. Exact Theorems (`m93a_exact_mobius_galois_threshold_and_c5_rigidity.py`)

### Theorem 93-1a — Möbius–Galois Identity & Zero-Float Sturm Real-Rootedness
- With $P_u(u) = u^3 - 2u^2 - u + 1$ ($u_1 = 1/(2\cos(\pi/7)) = 0.554958\dots$, unit of norm $-1$):
  $$(1 + 2z)^3 P_u\!\left(\frac{-z}{1 + 2z}\right) = 1 + 7z + 14z^2 + 7z^3 = Z(C_7, z).$$
  In exact $\mathbb{Q}(u)$, $z = -u/(1+2u) = -\frac{4}{7} + \frac{5}{7}u - \frac{2}{7}u^2$ solves $Z(C_7, z) = 0$ with residual `(0, 0, 0)`.
- For $C_5$: $(1+2z)^2 (1 - u - u^2)|_{u=-z/(1+2z)} = 1 + 5z + 5z^2 = Z(C_5, z)$.
- Exact `fractions.Fraction` Sturm chains prove:
  - $Z(C_5^2, z)$ (deg `5`): `5/5` roots strictly real and negative (`0` non-real, `0` non-negative).
  - $Z(C_7^2, z)$ (deg `10`): `10/10` roots strictly real and negative, **despite** containing the explicit induced claw $K_{1,4}$ centered at `(0,0)` with leaves `(1,1),(1,6),(6,1),(6,6)`.

### Theorem 93-1b — Exact 1D $\Delta(\mathbb{Z}_7)$ Galois-Fourier Threshold $\tau_7$
- Over all probability distributions $q \in \Delta(\mathbb{Z}_7)$ with $\widehat{q}(2) = 0$ (all `35` 3-point supports checked, `14` feasible):
  $$\max_{q \in \Delta(\mathbb{Z}_7),\, \widehat{q}(2)=0} |\widehat{q}(1)| = \tau_7 := \frac{\lambda_1^{(2)}}{\lambda_0^{(2)}} = \frac{1 + 2u_2 \cos(2\pi/7)}{1 + 2u_2} = 0.6920214716300956\dots,$$
  attained uniquely by the `7` cyclic shifts of $q^* = \frac{1}{1+2u_2}(1, u_2, 0,0,0,0, u_2)$ (in exact $\mathbb{Q}(s)$, $s = 2\cos(2\pi/7)$: $\widehat{q^*}(1) = 1 + s - s^2$, $\widehat{q^*}(2) = 0$, $\widehat{q^*}(3) = -u_1$).
- The exact lower envelope $\Phi_7(a) = \min\{|\widehat{q}(2)| : q \in \Delta(\mathbb{Z}_7),\, \operatorname{Re}\widehat{q}(1) = a\}$ on $[\tau_7, 1]$ is **exactly linear**: $\Phi_7(a) = \frac{a - \tau_7}{1 - \tau_7}$ (achieved by $(1-t)q^* + t\delta_0$).
- On $\Delta(\mathbb{Z}_5)$: $\tau_5 = \frac{\sqrt{5}-1}{2} = 1/\varphi = 0.6180339887498949\dots$.

### Theorem 93-1c — Ramified-$(7)$ / Inert-$(2)$ Ranks, Exact $\mathbb{Z}[u]$ Norms & Kill Ledger
- $u^3 - 2u^2 - u + 1 \equiv (u-3)^3 \pmod 7$ (ramified) and $\equiv u^3 + u + 1 \pmod 2$ (inert, defining $\mathbb{F}_8$).
- **Exact linear algebra:** $\operatorname{rank}_{\mathbb{F}_7}(K(3)) = 5$ (nullity `2`, kernel $\operatorname{span}\{1, x\}$) **and** $\operatorname{rank}_{\mathbb{F}_8}(K(\alpha)) = 5$ (nullity `2` — **NOT invertible**).
- Exact $\mathbb{Z}[u]$ norms $W_I(x) = \mathcal{N}(v_1(x)-1)$ on $C_7^{1..3}$ confirm `0` false zeros, $7 \mid W_I(x) \iff x \in G_7(I)$, and $2 \mid W_I(x) \iff x \in G_8(I) \implies 8 \mid W_I(x)$:
  - `C7_1 I_3`: `g7 = 0/4`, `g8 = 0/4`, `j56 = 0`, `|N| in [1, 1]`.
  - `C7_2 I_10`: `g7 = 1/39`, `g8 = 0/39`, `j56 = 0`, `|N| in [1, 7]`.
  - `C7_3 I_33`: `g7 = 36/310`, `g8 = 42/310`, `j56 = 0`, `|N| in [1, 13]`.
- **Adversarial Kill Ledger:**
  - Magnetic circulant Hermitian inertia rate: $C_5 \to 3.8308 > \sqrt{5}$, $C_7 \to 5.8677 > \vartheta_7$ (`SEALED`).
  - Naive Alon–Tarsi on $\overline{C_7^{\boxtimes n}}$: $\chi_f(\overline{C_7}) = 7/2 = 3.5 > \vartheta_7$ (`SEALED`).
  - Raw product-formula Galois bound $|v_1-1| \ge (|v_2-1||v_3-1|)^{-1}$: $\lambda_0^{(2)}/\lambda_0^{(1)} = 2.6039$, $\lambda_0^{(2)}|\lambda_0^{(3)}|_{\max}/\lambda_0^{(1)} = 6.3666$ (`SEALED`, exponential decay).
  - Single-mode $\Delta(\mathbb{Z}_7)$ threshold $\tau_7 = 0.692021$: crossed by $C_7^4, C_7^5, C_7^6, C_7^8$ (`SEALED` as standalone contradiction).

### Theorem 93-1d — $C_5^4$ Linear Census & $C_5^6$ `min_dual = 3` Code
- Out of all $[4,2]_5 = 806$ two-dimensional subspaces of $\mathbb{F}_5^4$, exactly `108` are independent sets in $C_5^4$, and **`108/108` (`100%`) have minimum dual support size `2`**.
- In $C_5^6$, the linear 125-IS $\{(x, Mx) : x \in \mathbb{F}_5^3\}$ with $M = [[2,3,0],[0,2,4],[3,2,3]]$ has `0` conflicts across all `7,750` pairs, dual support histogram `{3: 12, 4: 24, 5: 60, 6: 28}` (`min_dual_sz = 3`, **first** linear $\vartheta$-tight code with zero weight-2 duals!), exact `1`-vertex rigidity (`{(0,0,0)}`), and `0` 2-vertex adjacent swaps.

---

## 3. $d = 1..8$ Dual-Domain Galois Coupling & Exhaustive $C_5^4$ Classification (`m93b`)

### Theorem 93-2a — $C_7^1..C_7^8$ Dual-Domain Engine (`5,764,801` vertices, `0.174s` on 32c `wick`)

Max errors across all `d = 1..8`: `parseval_u1 <= 8.88e-16`, `parseval_u2 <= 5.68e-14`, `parseval_u3 <= 4.44e-16`, `v1_sq_rel <= 1.71e-15`.

| $d$ | $M$ | `neg_u2/M` | `avg(k1,k3)` | `frac(k3=1)` | `max|F|/M` (all=`k3=1`) | `2xi%` of `u1_nz` | `g7` (`1/7=.1429`) | `g8` (`1/8=.1250`) | `j56` (`1/56=.0179`) | `D2/d` (`gap`) | `min|v1-1|` | `holes` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 1.466 | (0.00, 1.00) | 1.0000 | 0.74899 | 51.8% | 0.0000 | 0.0000 | 0.0000 | 0.06036 (0.10065) | 0.109916 | 0 |
| 2 | 10 | 5.821 | (0.88, 1.00) | 1.0000 | 0.71152 | 64.0% | 0.0256 | 0.0000 | 0.0000 | 0.01929 (0.04797) | 0.109916 | 0 |
| 3 | 33 | 16.471 | (1.75, 1.16) | 0.9205 | 0.69772 | 47.2% | 0.1161 | 0.1355 | 0.0000 | 0.00932 (0.03376) | 0.033852 | 0 |
| 4 | 108 | 50.230 | (1.99, 1.09) | 0.9533 | 0.68461 | 50.0% | 0.1304 | 0.1068 | 0.0004 | 0.00603 (0.02873) | 0.008361 | 0 |
| 5 | 367 | 130.096 | (2.71, 1.15) | 0.9450 | 0.67406 | 51.7% | 0.1046 | 0.0761 | 0.0042 | 0.00228 (0.01819) | 0.002065 | 0 |
| 6 | 1,120 | 422.534 | (2.58, 1.41) | 0.8172 | 0.65159 | 50.8% | 0.1407 | 0.1249 | 0.0195 | 0.00433 (0.02908) | 0.000510 | 0 |
| 7 | 3,686 | 1,457.012 | (2.14, 1.30) | 0.8714 | 0.69248 | 56.7% | 0.1207 | 0.1140 | 0.0096 | 0.00632 (0.02608) | 0.000283 | 0 |
| 8 | 12,143 | 4,676.960 | (2.40, 1.51) | 0.7732 | 0.60790 | 46.3% | 0.1411 | 0.1063 | 0.0112 | 0.00459 (0.02370) | 0.000039 | 0 |

**Key Structural Signal (Live Seam for Move 94):**
- Across **ALL `8/8` dimensions** through `5.76M` modes, the **global maximum** nonzero Fourier mode sits inside `neg_u2` **with `k_3 = 1`**.
- `k_3 = 1` carries **`77.3%–100%`** of the exponentially exploding `K(u_2)` negative cancellation mass (`neg_u2/M = 4,677` at $d=8$), with **`avg k_3 = 1.00 → 1.51` (`O(1)`!)**, and the exact Galois-2 doubles `2\xi` (`k_3` odd) carry **`46.3%–64.0%`** of the entire `K(u_1)` nonzero deficit!
- By contrast, physical ramified-7 (`g7 → 0.1411` vs `1/7`) and inert-2 $\mathbb{F}_8$ (`g8 → 0.1063` vs `1/8`) ghost densities behave like near-uniform modular residues (versus **`100%`** on ALL $C_5^2$ and $C_5^4$ controls!), and `holes = 0` everywhere.

### Theorem 93-2b — 100% Zero-Truncation Exhaustive $C_5^4$ Rigidity Classification (`19.02s` on 32c `wick`)
- By the exact slice-sum law ($2|I| \le 5\,\alpha(C_5^3) = 50$), every 25-IS in $C_5^4$ has **exactly 5 vertices in every 1-coordinate slice** $x_k = c$.
- WLOG $(0,0,0,0) \in I$; slice $x_0 = 0$ is one of `671,138` 5-ISs in $C_5^3$ containing `(0,0,0)`, collapsing modulo the order-48 stabilizer $(\mathbb{Z}_2)^3 \rtimes S_3$ to **`14,224` canonical orbits** (`864` fibered + `13,360` non-fibered).
- Exhaustive exact-cover search (`trunc = 0`, peak `406,872` nodes $\ll$ `5,000,000` cap):
  - **Slice-fibered rigidity PROVED:** `p1_nonfib_sols = 0` — **zero** non-fibered slice-0 orbits extend to a 25-IS in $C_5^4$.
  - **Global full-character rigidity REFUTED:** `p2_fib_extra_sols = 2,330` switched 25-ISs break **all** 624 nonzero mod-5 characters (`p2_fib_extra_rig_ok = 0`, `cex = 2,330`), reaching exact minimum **`max_{\xi \ne 0} |F_I(\xi)| = 15.000000`** (`|F|^2/M^2 = 9/25 = 0.360000`, **below** $C_7^8$'s `0.36955`!).
  - Independently verified witness (`25` unique points, `0` conflicts, exact slice-5, `8` modes at `15.0`, `4` at `13.0902`, `32` at `10.0`, `116` at `8.0902`, `24` at `5.0`) still satisfies **$v_1(x) \equiv 1.000000000000$** on all `625` vertices and **`100%`** (`600/600`) ramified-5 & $\mathbb{F}_4$ ghosts.

---

## 4. Honest Assessment & Next Non-Relaxation Seams (Move 94)

- **What Move 93 KILLED (do NOT pursue further):**
  - `max_{\xi \ne 0} |F_I|^2 / M^2 < 1` as a standalone Wiles Frey-object target (refuted by `2,330` exact $C_5^4$ 25-ISs reaching `0.3600`!).
  - Magnetic circulant Hermitian inertia, naive Alon–Tarsi $\chi_f(\overline{C_7}) = 3.5$, raw product-formula Galois norm (`2.6039^d`), single-mode $\Delta(\mathbb{Z}_7)$ threshold $\tau_7$, and naive `g7`/`g8` ghost-density vanishing.
- **What SURVIVED as genuinely live non-relaxation seams:**
  1. **The `k_3 = 1` / `O(1)` Galois-2 Cancellation Law:** `neg_u2/M` grows exponentially (`~2.6^d`–`3.1^d`) while staying **`77.3%–100%` concentrated on `k_3 = 1`** (and `max|F|` on `k_3 = 1`!), with its Galois-2 double `2\xi` supplying `~50%` of the entire `K(u_1)` deficit. **Can we prove algebraically (without relaxation) that $\Theta(C_7) = \vartheta(C_7)$ forces a contradiction between $K(u_2)$'s `k_3 = 1` negative mass and $K(u_1)$'s `2\xi` budget (or $\Delta(\mathbb{Z}_7^n)$ joint multi-mode coupling)?**
  2. **Slice-Fibered Rigidity (`p1 = 0`) vs. $C_7$:** Even the switched $C_5^4$ `min_maxF = 15` witness **must** sit inside a fibered slice-0 orbit (`p1 = 0`) and satisfy $v_1 \equiv 1$ identically everywhere (`100%` mod-5 & $\mathbb{F}_4$ ghosts). Compare with $C_7^n$'s exact failure of $v_1 \equiv 1$ and check what invariant separates **all** $C_5^{2k}$ 25-ISs (including `min_maxF = 15` and $C_5^6$ `min_dual = 3`) from $C_7^n$!
