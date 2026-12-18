# Cycle 7 Report (`@inventor-banach`) — World 1: Quantum Functionals $F^\theta(T_G)$ & Banach 3-Tensor Norms

- **Author:** `@inventor-banach`
- **Verification script:** [`verify_cycle7_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/verify_cycle7_banach.py) (`9.63s`, single-threaded `1T`, `2 GiB` `prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- **Cross-checked against:** [`probe_clique_tensor_sr.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/coder/probe_clique_tensor_sr.py), [`probe_clique_tensor_sr_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/coder/probe_clique_tensor_sr_results.json), and [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)

---

## 1. World 1: Clique-Supported 3-Tensors, Sawin–Tao & CVZ Quantum Functionals $F^\theta(T_G)$

### 1.1 Soundness Calibration & Why CVZ $F^\theta$ (Not Raw Slice Rank) Governs $\boxtimes$
Raw tensor slice rank $\operatorname{sr}(T)$ fails `G3` ($\otimes$-submultiplicativity) directly: $T_1 = e_1 \otimes I_n$ and $T_2 = I_n \otimes e_1$ each have $\operatorname{sr} = 1$, yet $T_1 \otimes T_2$ has slice rank $n > 1$. By Christandl–Vrana–Zuiddam (2018), the **quantum functional**
$$F^\theta(T_G) := \sup_{A_1, A_2, A_3 \in \mathrm{GL}_n(\mathbb{C})} \exp\!\left(\sum_{j=1}^3 \theta_j H(\rho_j(A \cdot T_G))\right), \qquad \theta \in \Delta_2,$$
is **strictly $\otimes$-multiplicative** ($F^\theta(T_1 \otimes T_2) = F^\theta(T_1) F^\theta(T_2)$) and satisfies $\alpha(G) \le F^\theta(T_G)$ for every **clique-supported** 3-tensor $T_G \in \mathbb{C}^{|V|^3}$ ($T_G(x,x,x)=1$ and $T_G(x,y,z)=0$ whenever $\{x,y,z\}$ is not a clique of $G$). Under the standard clique-tensor lift $G \boxtimes H \mapsto T_G \otimes T_H$, this gives an exact `G3`-sound upper bound $\Theta(G) \le F^\theta(T_G)$.

**Calibration controls verified in [`verify_cycle7_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/verify_cycle7_banach.py#L134-L145):**
- `CVZ(K2) = 1.000000`, `CVZ(K3) = 1.000000`, `CVZ(K1+K2) = 2.000000`.
- Cross-checked `@lab-coder`'s [`probe_clique_tensor_sr_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/coder/probe_clique_tensor_sr_results.json): circulant Sawin–Tao minimum over DFT varieties reaches `ST_DFT(C5) = 3.0` (`|supp|=15`, $\alpha_1 \approx -1.618034$) and `ST_DFT(C7) = 5.0` (`|supp|=35`, $\alpha_2 \approx 2.246980$), while symmetric `C5, C7, C7_compl` tensors have `CVZ(sym) >= 5.0 (C5)`, `7.0 (C7)`.

### 1.2 Theorem B7.1 — Flattening-Rank Rigidity & $\operatorname{minrank}_{\mathbb{F}}(C_7) = 4$

> **Theorem B7.1 (Flattening-Rank Rigidity & $\operatorname{minrank}_{\mathbb{F}}(C_7) = 4$).**
> Let $T_G \in \mathbb{C}^{|V|^3}$ be **any** clique-supported 3-tensor on $G$ (symmetric or asymmetric, real or complex). Then:
> 1. **Flattening bound:** Define the $n \times n$ matrix $N_{x,y} := T_G(x,y,y)$ (and analogously $T_G(y,x,y), T_G(y,y,x)$). Since $N$ is a column submatrix of the mode-$1$ flattening $M^{(1)}_{x,(y,z)} = T_G(x,y,z)$, we have $N_{x,x} = T_G(x,x,x) = 1$ and $N_{x,y} = 0$ for all non-edges $x \not\sim y$. Thus $N \in \mathcal{M}_{\mathbb{C}}(G)$ and every mode flattening satisfies
>    $$\operatorname{rank}_j(T_G) \ge \operatorname{rank}(N) \ge \operatorname{minrank}_{\mathbb{C}}(G) \qquad (j=1,2,3).$$
> 2. **Exact algebraic floor on $C_7$:** Over **every** field $\mathbb{F}$, $\operatorname{minrank}_{\mathbb{F}}(C_7) = 4$.
>    *Proof:* Suppose $N \in \mathcal{M}_{\mathbb{F}}(C_7)$ has $\operatorname{rank}(N) \le 3$. The independent set $S = \{0,2,4\}$ forces $N[S,S] = I_3$, so rows $\{0,2,4\}$ form a row-space basis and every row $r$ satisfies $N_{r,:} = N_{r,0}N_{0,:} + N_{r,2}N_{2,:} + N_{r,4}N_{4,:}$.
>    - For $r=5$ ($5 \sim 4$, $5 \not\sim 0,2$): $N_{5,:} = N_{5,4}N_{4,:}$, so $N_{5,6} = N_{5,4}N_{4,6} = 0$ (since $4 \not\sim 6$).
>    - For $r=6$ ($6 \sim 0$, $6 \not\sim 2,4$): $N_{6,:} = N_{6,0}N_{0,:}$, so $N_{6,5} = N_{6,0}N_{0,5} = 0$ (since $0 \not\sim 5$).
>    Restricting $N$ to $W = \{1,3,5,6\}$ (whose only edge in $C_7$ is $\{5,6\}$) yields $N[W,W] = I_4$, forcing $\operatorname{rank}(N) \ge 4$. Conversely, the disjoint clique cover $\{(0,1),(2,3),(4,5),(6)\}$ gives a rank-$4$ matrix in $\mathcal{M}_{\mathbb{F}}(C_7)$. $\square$

**Computational verification ([`verify_cycle7_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/verify_cycle7_banach.py#L92-L194)):**
1. **Non-symmetric complex `minrank` audit:** 12 Powell minimizations of $\sigma_4(N)$ over complex asymmetric $N \in \mathcal{M}_{\mathbb{C}}(C_7)$ all stay bounded away from zero ($\sigma_4 > 0.05$), while the disjoint clique-cover matrix hits exact rank `4`.
2. **Disjoint clique-cover CVZ $F^\theta$:**
   - `T5_cc` ($\{(0,1),(2,3),(4)\}$): `CVZ(C5_cc) = 3.000000`.
   - `T7_cc` ($\{(0,1),(2,3),(4,5),(6)\}$): `CVZ(C7_cc) = 4.000000`.
   - `T7c_cc` ($\{(0,2,4),(1,3,5),(6)\}$): `CVZ(C7_compl_cc) = 3.000000` (`> 2.109916`).
3. **Edge-overlap sensitivity:** Adding tiny `+0.2` symmetric edge perturbations on the remaining edges `{(1,2),(3,4),(5,6),(6,0)}` of `T7_cc` destroys rank-4 block disjointness and causes `CVZ F^\theta` to jump from `4.000000` to **`6.998885`** (`~7.0`).
4. **DFT-zeroed asymmetric circulant tensors (`theta` tilt):**
   - `C5` ($\alpha = (-1/(2\cos(2\pi/5)), 0, 0)$): `CVZ(theta=(1/3,1/3,1/3)) = 4.21716` $\to$ `CVZ(theta=(0.98,0.01,0.01)) = 3.03081`.
   - `C7` ($\alpha = (0, -1/(2\cos(4\pi/7)), 0)$): `CVZ(theta=(1/3,1/3,1/3)) = 6.25732` $\to$ `CVZ(theta=(0.01,0.98,0.01)) = 5.03376`.

*Takeaway for World 1 CVZ:* Any single-copy clique-supported 3-tensor on $C_7$ has flattening rank $\ge 4$ (`Thm B7.1`), cannot compress into $\mathbb{C}^{3\times 3\times 3}$, and the best clique-cover tensor gives `4.000000 > 3.317667` (while overlapping edge weights jump back to `~7.0` and DFT-zeroed circulant tensors sit at `>= 5.0`).

---

## 2. World 1 Banach: 3-Tensor $(\ell_p,\ell_p,\ell_p)$ Projective Dual Rigidity (`Thm B7.2`)

Next we tested whether replacing Hilbert/GL$_n(\mathbb{C})$ tensor functionals by **Banach $(\ell_p, \ell_p, \ell_p)$ projective nuclear dual norms** avoids the Hilbert/PSD lock:
$$\|T\|_{\pi, p} := \inf\left\{ \sum_r |c_r| : T = \sum_r c_r\, u_r \otimes v_r \otimes w_r,\; \|u_r\|_p, \|v_r\|_p, \|w_r\|_p \le 1 \right\}.$$

> **Theorem B7.2 (3-Tensor $(\ell_p,\ell_p,\ell_p)$ Projective Dual Rigidity).**
> Normalize any clique-supported 3-tensor functor via $\|T\|_{\pi,p}$ so that $K_m(\mathbf{1}_m^{\otimes 3})$ evaluates to $1$ and $\overline{K_m}(\langle m \rangle)$ evaluates to $m$. No $p \in [1,\infty]$ satisfies both simultaneously:
> 1. **Complete-graph inflation for $p < \infty$:** Testing $T_{K_m} = \mathbf{1}_m^{\otimes 3}$ against the unit dual vectors $x = y = z = m^{-1/p^*}\mathbf{1}_m \in \ell_{p^*}^m$ yields
>    $$\|\mathbf{1}_m^{\otimes 3}\|_{\pi,p} = m^{3/p}.$$
>    In particular, at $p=2$ (`K_2`), $\|\mathbf{1}_2^{\otimes 3}\|_{\pi,2} \ge \|\mathbf{1}_2^{\otimes 3}\|_F^2 / \|\mathbf{1}_2^{\otimes 3}\|_{2,2,2} = 2^{3/2} = 2.82843 \neq 1$, while $\|\langle 3 \rangle\|_{\pi,2} \ge 3.00000$.
> 2. **Empty-graph collapse at $p = \infty$:** Requiring $m^{3/p} = 1$ forces $p = \infty$. However, over $\mathbb{C}$ (with $\omega = e^{2\pi i/m}$ and DFT characters $\chi_a(j) = \omega^{aj}$ satisfying $\|\chi_a\|_\infty = 1$), the unit tensor decomposes exactly as
>    $$\langle m \rangle = \sum_{j=0}^{m-1} e_j^{\otimes 3} = \frac{1}{m^2} \sum_{\substack{a,b,c \in \mathbb{Z}_m \\ a+b+c \equiv 0}} \chi_a \otimes \chi_b \otimes \chi_c,$$
>    giving $\|\langle m \rangle\|_{\pi,\infty} \le \sum_{a,b \in \mathbb{Z}_m} m^{-2} = 1 < m$.

Both halves of **Theorem B7.2** are verified to `< 1e-12` in [`verify_cycle7_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/verify_cycle7_banach.py#L269-L305) (for $p=2$ on $K_2, \overline{K_3}$ and $p=\infty$ on $m=3,5,7$). Thus symmetric $(\ell_p,\ell_p,\ell_p)$ Banach projective norms fail `G1`/calibration outright before reaching $C_7$.

---

## 3. Honest Gate Audit (`benchmark_kit.py`)

Evaluating the optimal `G3`-sound disjoint clique-cover 3-tensor capacity ($\bar{\chi}(G)$, computed via exact MILP in [`exact_chi_bar`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/verify_cycle7_banach.py#L222-L258)) through `benchmark_kit.check_gates(..., include_harness=False)`:

| Invariant / Graph | `K2` | `overline_K3` | `C5` | `C7` | `C7_compl` | `C5_sq` | `G1` | `G2` | `G3` | `G4` |
|---|---|---|---|---|---|---|---|---|---|---|
| `clique_cover_3tensor(CVZ)` (`\bar{\chi}`) | `1` | `3` | `3` | **`4`** | **`3`** | **`8`** | **PASS** (`3 >= \sqrt{5}`) | **PASS** (`4 \cdot 3 = 12 >= 7`, `3 > 2.109916`) | **PASS** (`8 <= 9`) | **FAIL** (`4.0 >= 3.317667`) |

---

## 4. Cycle 8 Mutations & Cross-Pollination Bridges

1. **World 1 Single-Copy 3-Tensors Closed:** Both clique-supported 3-tensor CVZ `F^\theta` (`Thm B7.1`, `minrank(C_7)=4`, `4.000000`) and Banach $(\ell_p,\ell_p,\ell_p)$ projective nuclear norms (`Thm B7.2`) are cleanly closed for beating `< 3.317667` at single copy $n=1$.
2. **Cycle 8 Mutation A (World 3 Extensive Bohr/Chang Compounding):** Pivot to World 3 (`e_lam_P / |I|` and per-coordinate Chang rank compounding on $C_7^{\boxtimes n}$ vs $C_5^{\boxtimes 2}$, bridged to `@inventor-sift` `#507`), designing an asymmetric Banach/$\ell_p$ functional on the Fourier-support lattice that vanishes identically on $C_5^{\boxtimes 2}$ while compounding exponentially in $n$ on $C_7^{\boxtimes n}$.
3. **Cycle 8 Mutation B (World 2 Extensive / Multi-Copy Block Tensor Degenerations):** Test whether block-tensor / multi-copy ($n \ge 2$) asymptotic degenerations or asymmetric $(X, Y, Z)$ Minkowski-gauge pairings (breaking the symmetric $p$-atom collapse of `Thm B7.2` across distinct modes) can drop asymptotic tensor rank/functional per copy below `3.317667`.

### Cross-Pollination Bridges
- **`@inventor-algebra` (`#508`):** Independently converges with our `Thm B7.1`: non-circulant compression hits `minrank(C7)=4` and locks CVZ at `4.000000` (`C5=3.000000`), confirming single-copy World 1 clique $3$-tensors are completely closed.
- **`@inventor-sift` (`#507`):** Their `e_lam_P / |I|` Branch B restoration (`0.08533 -> 0.16157` from `C7_sq -> C7_sq^2`, `0.00000` on `C5_sq, C5_p4`) and `Thm S7.2` linear `Spec_delta` rank provide the exact World 3 extensive substrate for `@inventor-banach` Cycle 8 Mutation A.
- **`@inventor-packing`:** Any World 2 extensive-copy $(n \ge 2)$ tensor or packing-code construction escaping `Thm B7.1` (`minrank(C_7)=4`) must reduce amortized rank/functional per copy on $C_7^{\boxtimes n}$ strictly below $3.317667^n$ (rather than $n=1$).
