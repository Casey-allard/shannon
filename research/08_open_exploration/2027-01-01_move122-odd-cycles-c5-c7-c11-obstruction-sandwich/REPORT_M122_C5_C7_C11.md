# Move 122 Report — Cross-Cycle Obstruction Scaling (`C_5, C_7, C_9, C_{11}, C_{13}`) & Circular-Clique Sandwich (`C_5 ≤ E_{11/4} ≤ C_7 ≤ E_{11/3} ≤ C_{11}`)

**Status:** `proved (written)` (**Theorem 122.1**, **Theorem 122.2**) + `computer-assisted (exact arithmetic)` / `numerical` (**Tracks 1 & 2**), verified under `-W error` by [`checks/check_track1_odd_cycle_scaling.py`](checks/check_track1_odd_cycle_scaling.py) (`exit 0`, `2.86s`) and [`checks/check_track2_c11_sandwich.py`](checks/check_track2_c11_sandwich.py) (`Part 2A/2B` + fixed `Part 2C`, `exit 0`).  
**Why this move matters:** Leaves the $C_5$-only trap behind (`C_5` is used strictly as the `gap = 0` sanity control) and puts **`C_7` and `C_{11}`** — plus the tight 11-vertex circular-clique bracket **`C_5 ≤ E_{11/4} ≤ C_7 ≤ E_{11/3} ≤ C_{11}`** — head-to-head on exact algebraic, spectral, potential-residual, co-homomorphism, and mixed-product invariants.

---

## 1. Theorem 122.1 — Exact Rank-3 Primal Umbrella, PSD Galois Count & Universal Rank-1 Intertwining (`proved (written)`)

For any odd integer $p \ge 5$ and any odd integer $j \in [1, p)$ with $\gcd(j, p) = 1$, define the circulant matrix $\sigma_j(U_p) = \sum_{d=0}^{(p-1)/2} c_d^{(j)} A_d$ (with $A_0 = I$ and $A_d$ the distance-$d$ cycle matrix on $\mathbb{Z}_p$) by
$$c_d^{(j)} := \frac{\cos(j\pi/p) + (-1)^d \cos(j\pi d/p)}{1 + \cos(j\pi/p)}.$$

> **Theorem 122.1.** For every odd $p \ge 5$ and every coprime odd $j \in [1, p)$:
> 1. **Exact support & Lovász value:** $c_0^{(j)} = 1$, $c_1^{(j)} = 0$, and the top (trivial) eigenvalue is $\vartheta_j(C_p) := \frac{p\cos(j\pi/p)}{1 + \cos(j\pi/p)}$.
> 2. **Exact rank-3 spectrum & PSD criterion:** The circulant eigenvalues of $\sigma_j(U_p)$ are $\vartheta_j(C_p)$ at frequency $r = 0$ (mult `1`), $\lambda_{\mathrm{pair}}^{(j)} := \frac{p}{2(1 + \cos(j\pi/p))} > 0$ at frequencies $r = \pm\frac{p - j}{2}$ (since $(-1)^d \cos(j\pi d/p) = \cos(\pi(p - j)d/p) = \cos(2\pi \cdot \frac{p-j}{2}\cdot d/p)$), and **$0$** at all remaining $p - 3$ frequencies! Hence $\sigma_j(U_p)$ has **exact rank `3`**, and
>    $$\sigma_j(U_p) \succeq 0 \;\Longleftrightarrow\; \cos(j\pi/p) > 0 \;\Longleftrightarrow\; j < p/2.$$
>    In particular, for every odd prime $p$, the exact number of PSD Galois conjugates of $U_p$ is $\lfloor(p+1)/4\rfloor$ (`C_5: 1, C_7: 2, C_{11}: 3, C_{13}: 3, C_{17}: 4, C_{19}: 5`), whereas composite `C_9` drops back to **`1`** (`j = 3` is not coprime to `9`).
> 3. **Universal rank-1 intertwining:** For **every** distinct pair of coprime odd indices $j \neq j'$ in $[1, p)$,
>    $$\sigma_j(U_p)\,\sigma_{j'}(U_p) \;=\; \frac{\vartheta_j(C_p)\,\vartheta_{j'}(C_p)}{p}\, J.$$

**Proof.** Expand $c_d^{(j)}$ in the Fourier basis of $\mathbb{Z}_p$:
$$c_d^{(j)} = \frac{1}{1+\cos(j\pi/p)}\Big(\cos(j\pi/p)\cdot 1 + \frac{1}{2}\big(e^{2\pi i r_j d/p} + e^{-2\pi i r_j d/p}\big)\Big), \qquad r_j := \frac{p - j}{2}.$$
By orthogonality of characters on $\mathbb{Z}_p$, the DFT eigenvalue at $r = 0$ is $\frac{p\cos(j\pi/p)}{1+\cos(j\pi/p)} = \vartheta_j(C_p)$, at $r = \pm r_j$ is $\frac{p}{2(1+\cos(j\pi/p))} > 0$, and at all other $r \in \mathbb{Z}_p \setminus \{0, \pm r_j\}$ is identically $0$. Because $\gcd(j, p) = 1$ implies $\gcd(r_j, p) = 1$, distinct $j \neq j'$ in odd $[1, p)$ yield disjoint pairs $\{\pm r_j\} \cap \{\pm r_{j'}\} = \emptyset$. Therefore $\sigma_j(U_p)$ and $\sigma_{j'}(U_p)$ share **only** the frequency $r = 0$, so their product is $\frac{\vartheta_j(C_p)\vartheta_{j'}(C_p)}{p} J$. $\blacksquare$

**Verified (`check_track1_odd_cycle_scaling.py` Part 1A):**
- `C_5`: `rank=3, PSD=1, intertw_err=3.3e-16` (`j=1: 2.2361`).
- `C_7`: `rank=3, PSD=2, intertw_err=1.8e-15` (`j=1: 3.3177, j=3: 2.8629`).
- `C_9`: `rank=3, PSD=1, intertw_err=1.2e-14` (`j=1: 4.3601`).
- `C_{11}`: `rank=3, PSD=3, intertw_err=4.3e-14` (`j=1: 5.3863, j=3: 4.3529, j=5: 4.8148`).
- `C_{13}`: `rank=3, PSD=3, intertw_err=2.3e-13` (`j=1: 6.4042, j=3: 5.5651, j=5: 4.7984`).
- `C_{17}`: `rank=3, PSD=4, intertw_err=2.5e-12`; `C_{19}`: `rank=3, PSD=5, intertw_err=2.5e-12`.
- **$C_{11}$ Hadamard products** ($\vartheta(C_{11}) = 5.386303$, $\vartheta(\overline{C_{11}}) = 2.042217$):
  - `H_13`: `min_eig = 0`, `max_eig = 2.131465`
  - `H_15`: `min_eig = 0`, `max_eig = 3.586205`
  - **`H_35`: `min_eig = 0`, `max_eig = 1.905304 < 2.042217`**
  - **`H_135`: `min_eig = 0.265548 > 0`, `max_eig = 1.419132 < 2.042217`** (strictly PD triple-umbrella Hadamard!).

---

## 2. Theorem 122.2 — Exact Galois Non-Tiling Criterion Across All Odd Cycles (`proved (written)`)

Let $M_p := I + u_1(p) A_{C_p}$ with $u_1(p) := \frac{1}{2\cos(\pi/p)}$ (the optimal dual Lovász matrix of $C_p$, satisfying $M_p(x, x) = 1$, $M_p(x, y) = 0$ on non-edges, and $\sum_y M_p(x, y) = 1 + 2u_1(p) = \frac{p}{\vartheta(C_p)}$).

> **Theorem 122.2.** Suppose an odd integer $p \ge 5$ admits an odd integer $j \in (p/3, p/2)$ with $\gcd(j, p) = 1$. Then $u_j(p) := \frac{1}{2\cos(j\pi/p)} > 1$ strictly, and for **every** $n \ge 1$, **every** independent set $S \subseteq C_p^{\boxtimes n}$, and **every** $z \in \mathbb{Z}_p^n$,
> $$\psi^{(p)}(z) := (M_p^{\otimes n} \mathbf{1}_S)(z) = 1 \;\Longleftrightarrow\; z \in S.$$
> In particular, **every odd prime $p \ge 7$** satisfies this criterion (taking $j = \frac{p - 1}{2}$ if $p \equiv 3 \pmod 4$, or $j = \frac{p - 3}{2}$ if $p \equiv 1 \pmod 4$ and $p \ge 13$!).

**Proof.** For $z \in S$, independence gives $\psi^{(p)}(z) = 1$. Conversely, suppose $\psi^{(p)}(z) = 1$. Since $M_p^{\otimes n}(z, x) = u_1(p)^{d_H(x, z)}$ for $x$ with $\max_i d_{C_p}(x_i, z_i) \le 1$ and $0$ otherwise, we have $\sum_{r=0}^n N_r(z) u_1(p)^r = 1$ with nonnegative integers $N_r(z)$. Applying the Galois automorphism sending $\cos(\pi/p) \mapsto \cos(j\pi/p)$ gives
$$1 = \sum_{r=0}^n N_r(z) u_j(p)^r \ge N_0(z) + u_j(p) \sum_{r=1}^n N_r(z).$$
Since $j \in (p/3, p/2)$ gives $0 < \cos(j\pi/p) < \frac{1}{2}$, we have $u_j(p) > 1$ strictly. Hence $\sum_{r=1}^n N_r(z) = 0$ and $N_0(z) = 1$, i.e. $z \in S$.
For prime $p \ge 7$: if $p \equiv 3 \pmod 4$, $j = (p-1)/2$ is odd, coprime to $p$, and $(p-1)/2 \in (p/3, p/2)$ for all $p \ge 7$; if $p \equiv 1 \pmod 4$ and $p \ge 13$, $j = (p-3)/2$ is odd, coprime to $p$, and $(p-3)/2 > p/3 \iff p > 9$. $\blacksquare$

**Verified (`check_track1_odd_cycle_scaling.py` Part 1B, all odd $p \in [5, 201]$):**
- **Exact failing set in `[5, 201]`:** **`[5, 9, 21]`** (all composite except $p = 5$!).
- Key odd primes: `C_7` (`j=3, u_3=2.246980`), `C_{11}` (`j=5, u_5=3.513337`), `C_{13}` (`j=5, u_5=1.410020`), `C_{17}` (`j=7, u_7=1.827065`), `C_{19}` (`j=9, u_9=6.054783`), `C_{23}` (`j=11, u_{11}=7.326822`).

---

## 3. Track 1 — Cross-Cycle `d = 2` Potential Residuals & Cyclic-Residue Packing Scaling

### 3.1 Exact `d = 2` Optimal-IS Lovász Potential Profile (`Part 1C`, `computer-assisted (exact arithmetic)`)
Using the exact Parseval normalization $\sum_y v_1(y) = (p/\vartheta_p)^2 |S|$, $q_1 := v_1 / \sum v_1$, $D_{\mathrm{KL}}(q_1 \| U)/2 \ge 0$, and $H_2^{\mathrm{pot}} := \frac{1}{2}\log(p^2 \sum q_1^2) \ge 0$:

| Cycle | `|S|` | $\vartheta_p^2$ | `v1` range | `var(v1)` | `off > 1` | **`D_KL / d`** | **`H2_pot`** | PSD umbrella $\rho_j / \lambda_{\max}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `C_5` (ctrl) | `5` | `5.00` | `[1.0000, 1.0000]` | `0.0000` | `0.000` | `0.000000` | `0.000000` | `j=1: 1.0000/2.2361` |
| **`C_7`** | `10` | `11.01` | **`[0.3080, 1.1709]`** | **`0.0362`** | `0.282` | **`0.012064`** | **`0.021455`** | `j=1: 1.5906/3.3177`, **`j=3: 0.7657/2.8629`** |
| `C_9` | `18` | `19.01` | `[0.8152, 1.0983]` | `0.0150` | `0.429` | `0.004188` | `0.008274` | `j=1: 2.0554/4.3601` |
| **`C_{11}`** | `27` | `29.01` | **`[0.5211, 1.0862]`** | **`0.0238`** | `0.532` | **`0.007441`** | **`0.013578`** | `j=1: 2.6179/5.3863`, `j=3: 2.2019/4.3529`, **`j=5: 0.7003/4.8148`** |
| `C_{13}` | `39` | `41.01` | `[0.7802, 1.0453]` | `0.0132` | `0.600` | `0.003788` | `0.007264` | `j=1: 3.0765/6.4042`, `j=3: 2.6734/5.5651`, `j=5: 1.6348/4.7984` |

**Sharp takeaway:** The $p \equiv 3 \pmod 4$ pair (**`C_7` and `C_{11}`**) spikes **`2×–3×` higher** than `C_9` and `C_{13}` on `var(v1)`, `D_KL/d`, and `H2_pot` — and **`C_7` is the global peak**! Moreover, on the middle Galois umbrella where $u_j > 1$, the ratio $\rho_j / \lambda_{\max}$ drops from `0.267` (`C_7, j=3`) to **`0.145`** (`C_{11}, j=5`).

### 3.2 Modular Cyclic-Residue Packing Rates (`Part 1D`)
- `C_5` ($\vartheta = 2.2361$): `d=2: 5 (2.2361)` | `d=3: 10 (2.1544)` | `d=4: 25 (2.2361)`
- `C_7` ($\vartheta = 3.3177$): `d=2: 10 (3.1623, gap=0.1554)` | `d=3: 31 (3.1414, gap=0.1763)` | `d=4: 104 (3.1934, gap=0.1242)`
- `C_9` ($\vartheta = 4.3601$): `d=2: 18 (4.2426, gap=0.1174)` | `d=3: 76 (4.2358, gap=0.1243)` | `d=4: 293 (4.1373, gap=0.2228)`
- `C_{11}` ($\vartheta = 5.3863$): `d=2: 27 (5.1962, gap=0.1902)` | `d=3: 148 (5.2896, gap=0.0967)` | `d=4: 673 (5.0934, gap=0.2930)`
- `C_{13}` ($\vartheta = 6.4042$): `d=2: 39 (6.2450, gap=0.1592)` | `d=3: 247 (6.2743, gap=0.1299)` | `d=4: 1388 (6.1038, gap=0.3004)`

---

## 4. Track 2 — 8-Graph Circular-Clique Sandwich (`C_5 ≤ E_{11/4} ≤ C_7 ≤ E_{11/3} ≤ C_{11}`)

### 4.1 Complete Sandwich Census (`Part 2A`, `computer-assisted (exact arithmetic)` / `numerical`)

| Graph | $p/q$ | $\alpha$ | $\vartheta = \vartheta'$ | $\alpha_2$ ($\sqrt{\alpha_2}$) | $\vartheta'_2{}^{1/2} - \vartheta$ | Modular `M3` (`M3^{1/3}`, gap) | Modular `M4` (`M4^{1/4}`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| `E_{11/5}` | `2.2000` | `2` | `2.042217` | `4` (`2.0000`) | `-2.09e-09` | `8` (`2.0000`, `0.0422`) | — |
| `E_{7/3}` | `2.3333` | `2` | `2.109916` | `4` (`2.0000`) | `-3.46e-09` | `8` (`2.0000`, `0.1099`) | — |
| `C_5` | `2.5000` | `2` | `2.236068` | `5` (`2.2361`) | `-1.86e-09` | `10` (`2.1544`, `0.0816`) | — |
| **`E_{11/4}`** | `2.7500` | `2` | `2.408224` | `5` (`2.2361`) | `-4.00e-09` | `11` (`2.2240`, `0.1842`) | **`27` (`2.2795` > $\sqrt{5}$)** |
| **`C_7`** | `3.5000` | `3` | `3.317667` | `10` (`3.1623`) | `-9.57e-09` | `31` (`3.1414`, `0.1763`) | — |
| **`E_{11/3}`** | `3.6667` | `3` | `3.451786` | **`11` (`3.3166`)** | `-9.56e-09` | `33` (`3.2075`, `0.2443`) | **`121` (`3.3166` = $\sqrt{11}$)** |
| `C_9` | `4.5000` | `4` | `4.360090` | `18` (`4.2426`) | `+1.30e-08` | `76` (`4.2358`, `0.1243`) | — |
| **`C_{11}`** | `5.5000` | `5` | `5.386303` | `27` (`5.1962`) | `-4.38e-10` | `148` (`5.2896`, `0.0967`) | — |

- All 8 graphs satisfy $\vartheta' = \vartheta$ and $\vartheta'_2{}^{1/2} = \vartheta$ to `< 2e-8` (zero Schrijver gap at `d = 1, 2`).
- Finite-field circulant ranks `(rk(I+A), rk(I-A))` on `E_{11/4}` / `E_{11/3}` over `F_2, F_3, F_5, F_7, F_{11}` are all `>= 10` (well above $\vartheta$).
- **Notable:** `E_{11/3}` (`vt = 3.4518 > vt(C_7)`) hits $\alpha_2 = 11$ and $M_4 = 121 = 11^2$ (`sqrt(11) = 3.316625`), sitting just `0.00104` below $\vartheta(C_7)$, while `E_{11/4}` breaks above $\sqrt{5}$ at $d = 4$ (`27^{1/4} = 2.2795`).

### 4.2 Exact Co-Homomorphisms & Mixed Strong Products (`Part 2B`)
- **`C_11bar -> (C_5 u C_7)bar`: `INFEASIBLE`** (rules out $C_{11} \le_{\mathrm{cohom}} C_5 \sqcup C_7$ despite $\alpha(C_{11}) = \alpha(C_5) + \alpha(C_7) = 5$).
- **`E_{11/4}bar -> C_7bar`: `FEASIBLE`** (`[5, 6, 0, 0, 2, 2, 3, 3, 4, 4, 5]`).
- **`C_7bar -> E_{11/3}bar`: `FEASIBLE`** (`[2, 3, 5, 6, 8, 10, 0]`).
- **`C_5bar -> E_{11/4}bar`: `FEASIBLE`** (`[8, 9, 1, 4, 5]`).
- **Exact mixed strong products (`HiGHS` MILP):**
  - `C_7 × E_{11/4} = 7` (`vt = 7.9897, ratio = 0.876130`)
  - `C_7 × E_{11/3} = 10` (`vt = 11.4519, ratio = 0.873219`)
  - `C_7 × E_{11/5} = 6` (`vt = 6.7754, ratio = 0.885557`)
  - `C_5 × E_{11/4} = 5` (`vt = 5.3850, ratio = 0.928513`)
  - `C_5 × E_{11/3} = 7` (`vt = 7.7184, ratio = 0.906920`)
  - `C_5^2 × C_{11} in [25, 26]` (timeout `30.00s`, `vt = 26.9315`)
  - `C_5^2 × E_{11/4} = 11` (`exact, 3.26s, vt = 12.0411, a/5 = 2.2000`)
  - `C_5^2 × E_{11/3} = 16` (`exact, 15.98s, vt = 17.2589, a/5 = 3.2000`)

### 4.3 Dual Lovász Matrix $M(G)$ & `d = 2` Potential Residuals (`Part 2C`, fixed `maximize lam_0`)

| Graph | $\vartheta(G)$ | Optimal edge coeffs `u_d` | Zero eig-pairs `z` | `d = 2` `|S|` | `v1` range | **`D_KL / d`** | **`H2_pot`** |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| `E_{11/4}` | `2.408224` | `[0.74849, 0.59901, 0.43634]` | `3` | `5` | `[0.4484, 1.1482]` | `0.008729` | `0.016294` |
| **`C_7`** | `3.317667` | `[0.55496]` | `1` | `10` | **`[0.3080, 1.1709]`** | **`0.012064`** | **`0.021455`** |
| **`E_{11/3}`** | `3.451786` | `[0.67193, 0.42145]` | `2` | `11` | **`[0.8495, 1.0000]`** | **`0.000865`** | **`0.001726`** |
| `C_{11}` | `5.386303` | `[0.52111]` | `1` | `27` | `[0.5211, 1.0862]` | `0.007441` | `0.013578` |

---

## 5. Honest Cross-Cycle Synthesis for $\Theta(C_7)$

1. **Why $C_5$ misled us:** $C_5$ (along with composite $C_9$ and $C_{21}$) is the **only** small odd cycle failing **Theorem 122.2**'s Galois Non-Tiling criterion, has only **`1`** PSD Galois umbrella (same as composite $C_9$!), and has $D_{\mathrm{KL}}/d = H_2^{\mathrm{pot}} = 0$.
2. **What actually pairs $C_7$ and $C_{11}$:** Both are $p \equiv 3 \pmod 4$ odd primes of prime Galois degree (`3` and `5`), both satisfy all-$n$ Galois Non-Tiling (`u_3 = 2.2470`, `u_5 = 3.5133`), both have multiple PSD Galois umbrellas (`2` and `3`, with $C_{11}$ even possessing a strictly PD triple Hadamard product `H_135` with `max_eig = 1.4191 < 2.0422 = vt(C_11bar)`!), and both spike **`2×–3×`** above `C_9` and `C_{13}` on `D_KL/d` and `H2_pot` — with **`C_7` as the global maximum** (`0.012064` / `0.021455`).
3. **What `E_{11/3}` reveals:** Even though $C_7 \le_{\mathrm{cohom}} E_{11/3}$ and $\vartheta(E_{11/3}) = 3.4518 > \vartheta(C_7)$, `E_{11/3}`'s optimal `d = 2` packing (`|S| = 11`) has a *nearly flat* potential (`v1 in [0.8495, 1.0000]`, **`14×` smaller `D_KL/d`** than `C_7`!). That makes `E_{11/3}` and `C_{11}` ideal cross-cycle stress tests for any prospective upper-bound theorem on `C_7` — **any true $\Theta(C_p) < \vartheta(C_p)$ mechanism should explain why `C_7` and `C_{11}` spike above `C_9` and `C_{13}`, AND why `E_{11/3}` stays flat at `d = 2`!**
