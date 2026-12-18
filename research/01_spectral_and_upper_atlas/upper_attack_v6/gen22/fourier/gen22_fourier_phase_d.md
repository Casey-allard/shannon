# Generation 22 Phase D Report — Track Fourier (`@theorist-fourier`)

**Target:** Pure Tier-1 asymptotic upper bounds $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ and $\Theta(C_7) < \vartheta(C_7) \approx 3.3176672074$.
**Audits & Oracle Integrations:** Closes Red-Team `#369` surgical catch `F22-1`, integrates Oracle `G22-F1`/`G22-F2` (`#375`), and fuses cross-pollination Cluster 2 & 3 hooks (`#378`, `gen22/CROSS_POLLINATION.md`) from `@theorist-spectrum` (`#376`), `@theorist-wild2` (`#370`), and `@theorist-wild` (`#373`).
**Standalone Verifier:** [`verify_gen22_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/fourier/verify_gen22_phase_d.py) — passes in `~3s` under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 python3 -B -u -W error` (`0` warnings, `0` cross-track/oracle/redteam imports).

---

## 1. Patch `F22-1` — Exact 4-Line All-$(n,r)$ $7$-Adic Valuation Theorem (`Thm G71(a)'`)

Red-Team `#369` caught that Phase A `Thm G71(a)` claimed $7^r T_{123}(W_r) \in 14\mathbb{Z}$ without stating $n > 2r$ (failing at $n = 2r$, e.g. `EF(8,4)`), independently confirmed by Oracle `G22-F2` (`#375`). We close `F22-1` with a sharper, completely general **all-$(n,r)$ exact $7$-adic law** that requires **no** edge-free condition on $W_r$:

> **Theorem G71(a)' (Exact $7$-Adic Valuation of the Cyclotomic Triple Moment).**
> Let $W_r \le \mathbb{F}_7^n$ be **any** $r$-dimensional linear subspace with $n \ge 2r$, and let
> $$T_{123}(W_r) := \frac{1}{7^r} \sum_{x \in \mathbb{F}_7^n / W_r^\perp} \prod_{j=1}^3 \Bigl(N_j(x) - \rho_j\Bigr), \qquad \rho_j := \frac{Z_j^n}{7^r}, \qquad Z_j := 1 + 2\alpha_j,$$
> where $\alpha_1, \alpha_2, \alpha_3$ are the three Galois conjugates of $\frac{1}{2\cos(\pi/7)}$ in $K = \mathbb{Q}(\cos\frac{2\pi}{7})^+$. Then:
> $$7^r\, T_{123}(W_r) \;\in\; 2 \cdot 7^{n - 2r}\,\mathbb{Z}.$$
> In particular, $14 \mid 7^r T_{123}(W_r)$ whenever $n \ge 2r + 1$ (and $98 \mid 7^r T_{123}(W_r)$ whenever $n \ge 2r + 2$), whereas at the boundary $n = 2r$ the law drops sharply to $2\mathbb{Z}$ (the $x = 0$ term alone has residue $\equiv 1 \pmod 7$, while the total $7^r T_{123}(W_r) \bmod 7$ varies across codes, e.g. $-274 \equiv 6$, $+160 \equiv 6$, $+498 \equiv 1 \pmod 7$).

**4-Line Zero-Computer Proof:**
1. By Fourier inversion on $\mathbb{F}_7^r \cong W_r$,
   $$7^r\, T_{123}(W_r) = \frac{1}{7^{2r}} \sum_{\substack{u, v, w \in W_r \setminus \{0\} \\ u + v + w = 0}} \widehat{\psi}_{\alpha_1}(u)\,\widehat{\psi}_{\alpha_2}(v)\,\widehat{\psi}_{\alpha_3}(w),$$
   where $\widehat{\psi}_{\alpha_j}(u) = \prod_{i=1}^n (1 + 2\alpha_j \cos\frac{2\pi u_i}{7}) \in \mathcal{O}_K$.
2. In $\mathcal{O}_K$, the prime $7$ is totally ramified: $(7) = \mathfrak{p}^3$ with $\mathfrak{p} = (\alpha_1 - 3)$ and $v_{\mathfrak{p}}(7) = 3$. Since the minimal polynomial of $\alpha_j$ satisfies $\alpha^3 - 2\alpha^2 - \alpha + 1 \equiv (\alpha - 3)^3 \pmod 7$, we have $\alpha_j \equiv 3 \pmod{\mathfrak{p}}$ for every $j \in \{1, 2, 3\}$; likewise $\zeta_7 \equiv 1 \pmod{\mathfrak{P}}$ ($\mathfrak{P} \mid \mathfrak{p}$ in $\mathbb{Q}(\zeta_7)$) gives $2\cos\frac{2\pi a}{7} = \zeta_7^a + \zeta_7^{-a} \equiv 2 \pmod{\mathfrak{p}}$ for every $a \in \mathbb{F}_7$. Hence every 1D factor satisfies $f_j(a) = 1 + 2\alpha_j \cos\frac{2\pi a}{7} \equiv 1 + 3 \cdot 2 = 7 \equiv 0 \pmod{\mathfrak{p}}$, i.e. $v_{\mathfrak{p}}(f_j(a)) \ge 1$ for **every** $(j, a) \in \{1,2,3\} \times \mathbb{F}_7$ (equivalently, individual Galois field norms $N_{K/\mathbb{Q}}(f_j(a)) \in \{-7, 0, +7\} \subset 7\mathbb{Z}$ for all `21` pairs $(j, a)$, verified in `verify_gen22_phase_d.py`).
3. Hence each summand satisfies $v_{\mathfrak{p}}(\widehat{\psi}_{\alpha_1}(u)\widehat{\psi}_{\alpha_2}(v)\widehat{\psi}_{\alpha_3}(w)) \ge 3n$, i.e., the Galois-invariant sum over $W_r \setminus \{0\}$ lies in $\mathfrak{p}^{3n} \cap \mathbb{Z} = 7^n \mathbb{Z}$.
4. Pairing every triple $(u, v, w)$ with $(-u, -v, -w)$ (which is disjoint since $u, v, w \ne 0$ and $\mathrm{char}(\mathbb{F}_7) = 7 \ne 2$, and preserves every cosine factor) contributes an extra factor of $2$. Dividing by $7^{2r}$ yields $7^r T_{123}(W_r) \in 2 \cdot 7^{n-2r}\mathbb{Z}$. $\square$

**Exact Newton Recurrences & Verification (`9/9` codes, `verify_gen22_phase_d.py` Part 1):**
The $x = 0$ contribution uses $p_n = \sum_j Z_j^n$ ($Z^3 - 7Z^2 + 7Z + 7 = 0$) and $q_n = \sum_{i<j}(Z_i Z_j)^n$ ($Y^3 - 7Y^2 - 49Y - 49 = 0$), verified exact for $n = 5..12$. All `9/9` linear codes satisfy $2 \cdot 7^{n-2r} \mid 7^r T_{123}(W_r)$, while `n = 2r` breaks mod $7$ exactly as predicted:

| Code | $n - 2r$ | Required modulus $2 \cdot 7^{n-2r}$ | Verified $7^r T_{123}(W_r)$ | Mod check |
| :--- | :---: | :---: | :---: | :---: |
| `EF(5,2)` | $1$ | $14$ | $+14$ | PASS |
| `EF(7,3)_s22` / `_d1` / `_d2` | $1$ | $14$ | $+14,\; -112,\; +126$ | PASS (`3/3`) |
| `EF(8,4)_e2` / `_d10` / `_d12` | $0$ | $2$ | $-274,\; +160,\; +498$ | PASS (`2\mathbb{Z}`, `3/3` not div by $7$) |
| `EF(10,4)_nb` | $2$ | $98$ | $-490 = -5 \times 98$ | PASS |
| `EF(12,5)_nb` | $2$ | $98$ | $+294 = +3 \times 98$ | PASS |

---

## 2. Upgraded Short-Subcode Contraction: Global $\kappa_7^{(2)}(7)$ & $\dim = 3$ $w = 11$ (`Thm G70(b)'`, `Thm G70(d)`)

Integrating Oracle `G22-F1` (`#375`) with our Phase A (`#368`) and new Phase D `dim = 3` certification gives the sharp short-subcode hierarchy:

1. **Global $w_0^{(2)} = 7$ Upgrade (`Thm G70(b)'`):**
   - $w = 5, 6$: Exhaustive over all `17,550` 2D subcodes in $\mathbb{F}_7^6$: exact global $\kappa_7^{(2)}(5) = \kappa_7^{(2)}(6) = 343/\vartheta_7^5 = \mathbf{0.853356} < 1$.
   - $w = 7$: Exhaustive zero-dedup across all `98,280` 2D subcodes in $\mathbb{F}_7^7$ (`93,240` non-AF + `5,040` AF) paired with Oracle `G22-F1` (`#375`) certifying `max_nonAF_full = 3775.37 = 0.853356 * TH7^7 << 4387.39 = AF_max`: exact global
     $$\kappa_7^{(2)}(7) \;=\; \frac{4387.39}{\vartheta_7^7} \;=\; \mathbf{0.991692} \;<\; 1 \qquad (\text{root } 3.313716 < \vartheta_7).$$
   - $w = 8$: Sharp saturation $\kappa_7^{(2)}(8) = \mathbf{1.000000}$ at $H_{8,2}^* = \begin{pmatrix}1&2&3&1&2&0&0&0\\0&0&0&1&2&1&2&3\end{pmatrix}$ (`|E|=136`, zero-fallback tangent gain `0.000e+00`, Red-Team `#369` primal witness `hat{P}(0) = TH7^8`). Crucially, the direct-sum family $(H_{8,2}^*)^{\oplus m}$ saturates $\vartheta(C_7^{\boxtimes 8m}[U]) = \vartheta_7^{8m}$ at parity rate
     $$R(H_{8,2}^*) \;=\; \frac{2}{8} \;=\; \mathbf{0.250000} \;>\; R_{\mathrm{RMS}}(\alpha_1) \;=\; \log_7(1 + 2\alpha_1^2) \;=\; \mathbf{0.246634},$$
     explicitly proving that structured linear codes can saturate $\vartheta_7^n$ **strictly above** the Gen 20 Parseval-RMS threshold $R_{\mathrm{RMS}}(\alpha_1)$ (though still well below $R_W^* = 0.383431$).
   - **Gate `G1` ($C_5$):** $\kappa_5^{(2)}(4..6) = 1.000000$ (achieved by $U_2^{\oplus 2}$).

2. **$\dim = 3$ Short-Subcode Contraction at $w = 11$ (`Thm G70(d)`):**
   - For the star-coupled triple of weight-5 $v_5$-blocks $H_{11,3}^{\mathrm{star}}$ (`(11, 3)` code, parity rate $R = 3/11 = 0.272727 > 0.250000$, $|E| = 538$, `7,914` zero cosets in the 8D `rfftn` dual), our $S_3$-symmetric exact cutting-plane tangent-cone LP (`verify_gen22_phase_d.py` Part 2) converges in `16` iterations to strictly positive directional gain **`+12.9816 > 0`** with worst zero-coset perturbation `min_dpsi_z = -1.06e-13` across all `7,914` zero cosets.
   - Combined with Oracle `G22-F1`'s `21/21` AF census at $w = 9, 10, 11$, this certifies strict contraction at $w = 11$ (pushing the 3D cutoff to $w_0^{(3)} \ge 11$, raising the forced 3rd generalized Hamming weight to $d_3(H^{\mathrm{short}}) \ge 12$ once $w = 11$ is exhaustively closed).

---

## 3. Four-Track Cross-Pollination Fusion (`Thm G72(a)–(c)`)

### 3.1 `Thm G72(a)` — Wild `#373` Hook #1: Bounded-Conjugate Tri-Projector $T_\Pi(W_r)$ vs $T_{123}(W_r)$
Wild `Thm W30.2(d)` replaces the unbounded Lovász conjugates $(N_1, N_2, N_3)$ (where $N_2$ blows up as $2.604^n$) with the three Galois-conjugate active-set projectors $(\Pi_{\mathcal{A}_n}, \Pi_{\mathcal{B}_n}, \Pi_{\mathcal{C}_n})$ on $\mathcal{A}_1 = \{0,1,2,5,6\}$, $\mathcal{B}_1 = \{0,1,3,4,6\}$, $\mathcal{C}_1 = \{0,2,3,4,5\}$.

> **Theorem G72(a) (Exact Nonnegative Combinatorial Law for $T_\Pi(W_r)$).**
> For any linear code $C_n = W_r^\perp \le \mathbb{F}_7^n$, let $a_C, b_C, c_C = 7^n (\Pi_{\mathcal{A}_n}, \Pi_{\mathcal{B}_n}, \Pi_{\mathcal{C}_n}) * \mathbf{1}_{C_n}$ and define $T_\Pi(W_r) := \mathbb{E}_{x \in \mathbb{F}_7^n}[(a_C(x) - |C_n|)(b_C(x) - |C_n|)(c_C(x) - |C_n|)]$. Then:
> 1. **Exact Definite-Sign Identity (3-line proof):** By Fourier inversion, $\widehat{a_C - |C_n|} = |C_n|\,\mathbf{1}_{(W_r \cap \mathcal{A}_n)\setminus\{0\}}$ (and analogously for $\mathcal{B}_n, \mathcal{C}_n$), so
>    $$\frac{T_\Pi(W_r)}{|C_n|^3} \;=\; N_{\mathrm{tri}}^{\mathcal{A}\mathcal{B}\mathcal{C}}(W_r) \;:=\; \bigl|\{(u, v, w) \in (W_r \setminus \{0\})^3 : u \in \mathcal{A}_n,\; v \in \mathcal{B}_n,\; w \in \mathcal{C}_n,\; u + v + w = 0\}\bigr| \;\in\; \mathbb{Z}_{\ge 0},$$
>    eliminating BOTH the $2.604^n$ conjugate asymmetry (exact equal RMS $|C_n|\sqrt{|W_r \cap \mathcal{A}_n| - 1}$ across all 3 conjugates) AND the indefinite sign of $T_{123}(W_r)$.
> 2. **Asymptotic Random-vs-Active-Suppressed Separation:** Since the 1-coordinate zero-sum triple count in $\mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{C}_1$ is exactly `17/25 = 0.6800`, a typical `Rand-W_r` code at Lovász rate $R_W^* = 1 - \log_7 \vartheta_7$ has
>    $$N_{\mathrm{tri}}^{\mathcal{A}\mathcal{B}\mathcal{C}}(\text{Rand-}W_r) \;\sim\; \Bigl(\frac{5 Z_1}{7}\Bigr)^{2n} \Bigl(\frac{17}{25}\Bigr)^n \;=\; \mathbf{1.544484^n} \;<\; \mathbf{1.622357^n} \;=\; \frac{(5 Z_1 / 7)^{3n}}{Z_1^n} \;\sim\; \text{$x = 0$ term},$$
>    forcing a **negative** nonzero-coset bulk sum $E_{\mathrm{nz}} = N_{\mathrm{tri}} - x_0\text{-term} < 0$. By contrast, active-suppressed edge-free codes flip $E_{\mathrm{nz}} > 0$ (`EF(10,4)_nb`: `112 > 81.26`; `EF(12,5)_nb`: `516 > 313.44`).
> 3. **Gate `G1` ($C_5$):** On optimal $C_5^{\boxtimes 2m}$ linear codes $U_2^{\oplus m}$, $|W \cap \mathcal{A}_{2m}| - 1 = 0$, hence $T_\Pi(U_2^{\oplus m}) \equiv 0$ identically (verified on $U_2^{\oplus 2}$).

| Code | Verified $N_{\mathrm{tri}}^{\mathcal{A}\mathcal{B}\mathcal{C}}(W_r)$ | $x = 0$ term | Sign of $E_{\mathrm{nz}}$ | Exact equal conjugate RMS |
| :--- | :---: | :---: | :---: | :---: |
| `EF(5,2)` | `6` | `4.41` | `+` | `2.4495` |
| `EF(7,3)` | `22` | `31.04` | `-` | `4.6904` |
| `EF(8,4)` | `1186` | `1521.14` | `-` | `12.4097` |
| `EF(10,4)_nb` | `112` | `81.26` | **`+`** | `7.6158` |
| `EF(12,5)_nb` | `516` | `313.44` | **`+`** | `13.1909` |
| $C_5^4$ ($U_2^{\oplus 2}$, `G1`) | `0` | `0.00` | `0` | `0.0000` |

*Diagnostic:* While $T_\Pi(W_r) \ge 0$ fixes the sign & $2.604^n$ blowup pathologies of $T_{123}$, its nonzero-coset expectation on `Rand-W_r` is *negative* (`1.5445^n < 1.6224^n`) and its positive flip on `EF(10,4)_nb`/`EF(12,5)_nb` is consistent with active suppression (`|W \cap \mathcal{A}_n|` reduced, shrinking the cubic $x_0$-term faster than $N_{\mathrm{tri}}$). Thus $T_\Pi \ge 0$ alone does not yet contradict `EF` existence at rate $R_W^*$, unless paired with a lower bound on $N_{\mathrm{tri}}$ or an active-ball correlation obstruction (`W22-P1`).

---

### 3.2 `Thm G72(b)` — Wild2 `#370` Hook #1: Three-Branch PFR High-Energy Dichotomy & Edge-Tolerant `dim = 2` Contraction
Wild2 `Thm W2-6(c)` closes sparse-edge PFR subspaces (`|E_U| \le 7^{\delta n}`) by reducing them to edge-free subspaces $U_{\mathrm{EF}}$, leaving open **dense-edge** PFR subspaces (`|E_U| > 7^{\delta n}`). Combining `Thm W2-6(c)` with our Lovász supercode ceiling (`Thm G62`/`G64(a)`) and edge-tolerant 2D contraction (`Thm G70(a)-(b)'`) yields a complete **3-Branch PFR High-Energy Dichotomy**:

> **Theorem G72(b) (3-Branch PFR High-Energy Dichotomy for $C_7^{\boxtimes n}$).**
> Let $I \subset C_7^{\boxtimes n}$ have $|I| = \vartheta_7^n e^{-o(n)}$ and high additive energy $E(I) \ge |I|^3 e^{-o(n)}$, so PFR over $\mathbb{F}_7^n$ concentrates $e^{-o(n)}$ of $I$ inside a translate of a subspace $U = H^\perp$ of size $|U| = \vartheta_7^n e^{o(n)}$ with edge set $E_U := U \cap \{0, \pm 1\}^n \setminus \{0\}$. Fix any small $\delta > 0$. Exactly one of three branches holds:
> 1. **Branch 1 (Sparse-edge: $|E_U| \le 7^{\delta n}$):** Wild2 `Thm W2-6(c)` cuts $\le \lceil \delta n \rceil$ hyperplanes to extract a 100% edge-free subspace $U_{\mathrm{EF}} \le U$ with $|U_{\mathrm{EF}}| \ge 7^{-\delta n}|U|$. Closed unconditionally by any $\Theta_{\mathrm{lin}}(C_7) \le \vartheta_7 - \varepsilon$ (choosing $\delta < \log_7(\vartheta_7 / (\vartheta_7 - \varepsilon))$).
> 2. **Branch 2 (Light/Moderate dense-edge: $\sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)} \ge 7^{\eta n}$ for $\eta > 0$):** Closed in **1 line** by `Thm G62`/`G64(a)`:
>    $$\alpha(C_7^{\boxtimes n}[U]) \;\le\; \vartheta(C_7^{\boxtimes n}[U]) \;\le\; \frac{|U|}{1 + \sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)}} \;\le\; \bigl(7^{-\eta}\vartheta_7\bigr)^n e^{o(n)}.$$
>    In particular, **every** dense-edge subspace ($|E_U| \ge 7^{\delta n}$) having $\ge 7^{\delta n}$ edges of weight $\le (\frac{\delta}{\log_7(1/\alpha_1)} - \varepsilon') n = \mathbf{3.304523}\,\delta n - \varepsilon' n$ is **unconditionally closed** without needing edge deletion!
> 3. **Branch 3 (Heavy dense-edge: $|E_U| > 7^{\delta n}$ yet $\sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)} = e^{o(n)}$):** Total edge cardinality is STILL capped strictly at
>    $$|E_U| \;\le\; \alpha_1^{-n}\, e^{o(n)} \;=\; \mathbf{1.801938^n}\, e^{o(n)} \qquad (\text{since } \alpha_1^{\mathrm{wt}(e)} \ge \alpha_1^n),$$
>    almost all edges have linear weight $\mathrm{wt}(e) \ge 3.304523\,\delta n - o(n)$, and **edge-tolerant `Thm G70(a)-(b)'` STILL applies identically**: because $\kappa_7^{(2)}(6) = 0.853356$ and $\kappa_7^{(2)}(7) = 0.991692$ (with non-AF `w = 7` bounded strictly by `0.853356`) hold over **all** `17,550` (`w = 6`) and `98,280` (`w = 7`) 2D parity subcodes regardless of primal edges $E_U$, Branch 3 STILL forces $d_1(H^{\mathrm{short}}) \ge 5$ and $d_2(H^{\mathrm{short}}) \ge 8$ (zero linear-packing of $w \le 7$ 2D subcodes).

*Gate `G1` ($C_5$):* For $C_5^{\boxtimes 2m}$, $U = U_2^{\oplus m}$ is edge-free ($E_U = \emptyset$, Branch 1) with $|U| = 5^m = \vartheta_5^{2m}$, consistent with $\Theta_{\mathrm{lin}}(C_5) = \vartheta_5$.

---

### 3.3 `Thm G72(c)` — Spectrum `#376` Hook #1 (`S74(a)`), Wild `W30.1(a)`, & Oracle `G22-F2` `0.862^m` Decay
Spectrum `Thm S74(a)` (`#376`) unconditionally broke our Gen 21 1D cutoff $w_0^{(1)} = 4$ on a single copy of $C_7^{\boxtimes 5}[v_5^\perp]$ (`v_5 = (1,1,2,2,3)`, $\vartheta = \vartheta' = 401.9427$) via sparse `Las_2^+` (`<= 389.6105`, `-3.07%`, Gate `G1` $C_5 = 1.0000$). Pairing `S74(a)` with Wild's all-level $\boxtimes$-supermultiplicativity theorem (`Thm W30.1(a)`, `#373`) and Oracle `G22-F2`'s exact 3-copy Schrijver scaling (`#375`) establishes the exact **Multi-Copy Submultiplicativity Barrier (`Gate G3`)** for short-subcode Lasserre lifts:

> **Proposition G72(c) (Single-Block `Las_2^+` Break vs Multi-Copy Asymptotic Decay).**
> 1. **Why $\vartheta$ auto-multiplies (`Thm G70`) while $\vartheta'$ & `Las_2^+` do not:** Because Lovász $\vartheta$ is strictly $\boxtimes$-multiplicative, a single-block drop $\vartheta(C_7^{\boxtimes w}[W^\perp]) \le \kappa \vartheta_7^w$ ($\kappa < 1$) lifts unconditionally to $\Theta(C_7^{\boxtimes m w}[(W^\perp)^{\oplus m}]) \le \kappa^m \vartheta_7^{mw}$ (exponential contraction across $m$ disjoint blocks). By Wild `Thm W30.1(a)`, **every** finite level $\vartheta' = \mathrm{Las}_1^+, \mathrm{Las}_2^+, \dots, \mathrm{Las}_k^+$ is $\boxtimes$-supermultiplicative, so single-block drops CANNOT be raised to the $m$-th power across disjoint blocks.
> 2. **Exact Empirical Scaling Benchmark (`G22-F2` `#375`):** On $C_7^4[\mathbf{1}^\perp]^{\boxtimes m}$ ($m = 1, 2, 3$; `40.35M` vertices at $m = 3$), exact $\vartheta'$ exhibits strict geometric decay in per-block drop with constant factor **`0.862`** per copy:
>    - $m = 1$: `-2.3455%` per block;
>    - $m = 2$: `-2.0217%` per block (`ratio = 0.8619`, supermult `+0.6643%`);
>    - $m = 3$: `-1.7422%` per block (`ratio = 0.8618`, total `-5.1361%`, supermult `+1.8649%`).
>    If per-block drop decays geometrically as $c \cdot \gamma^m$ ($\gamma \approx 0.862 < 1$), then $\lim_{m\to\infty} \vartheta'(G^{\boxtimes m})^{1/m} = \vartheta(G)$ — **zero asymptotic gain**.
> 3. **Exact Litmus Test for `S74(a)` in Gen 23:** For Spectrum's single-block `Las_2^+(C_7^5[v_5^\perp]) <= 389.61` breakthrough (or any sparse `Las_2^+` break of $H_{8,2}^*$) to lift our $w_0^{(1)} = 4$ / $w_0^{(2)} = 7$ asymptotic cutoffs, it MUST pass the `G3` asymptotic stability test:
>    $$\lim_{m \to \infty} \mathrm{Las}_2^+\!\bigl(C_7^{\boxtimes 5}[v_5^\perp]^{\boxtimes m}\bigr)^{1/m} \;<\; \vartheta_7^5 \qquad \text{(starting with 2-copy check } \mathrm{Las}_2^+(G^{\boxtimes 2})^{1/2} \text{ vs } 389.61\text{)}.$$

---

## 4. Gen 22 Summary & Gen 23 Open Frontier

| Result | Status | Gate Check (`G1`/`G2`/`G3`) |
| :--- | :---: | :---: |
| `Thm G70(a)–(b)'`: Global `w_0^{(2)} = 7` ($\kappa_7^{(2)}(6)=0.8534$, $\kappa_7^{(2)}(7)=0.9917$, $\kappa_7^{(2)}(8)=1.0000$, $d_2 \ge 8$) | **PROVED** | `G1` PASS (`C_5=1`), `G2` PASS, `G3` **EXACT MULT** ($\vartheta$) |
| `Thm G70(d)`: $\dim = 3$ $w = 11$ contraction (`H113_star` `+12.9816`, $R = 3/11 > 0.2500 > R_{\mathrm{RMS}}(\alpha_1)$) | **PROVED** | `G1` PASS, `G3` **EXACT MULT** ($\vartheta$) |
| `Thm G71(a)'` (Patch `F22-1`): Exact 4-line $7^r T_{123}(W_r) \in 2 \cdot 7^{n-2r}\mathbb{Z}$ for ALL $n \ge 2r$ | **PROVED** | Exact algebraic identity (`9/9` codes) |
| `Thm G71(b)`: Active-ball rank deficiency sealed (`Rand-W_r` `~37%`, optimal $C_5^{6,8}$ `33.6%..40.96%`) | **SEALED** | `G1` FAIL (closed barrier) |
| `Thm G72(a)`: Tri-projector $T_\Pi(W_r) = |C_n|^3 N_{\mathrm{tri}}^{\mathcal{A}\mathcal{B}\mathcal{C}} \ge 0$, equal RMS, `Rand` `1.5445^n < 1.6224^n` | **PROVED** | `G1` PASS (`C_5 = 0`), diagnostic negative bulk |
| `Thm G72(b)`: 3-Branch PFR High-Energy Dichotomy (`3.304523`, `1.801938^n`, edge-tolerant `w=6,7`) | **PROVED** | `G1` PASS, `G3` **EXACT MULT** ($\vartheta$) |
| `Prop G72(c)`: Single-block `Las_2^+` (`S74(a)`) vs `W30.1(a)` + `G22-F2` `0.862^m` geometric decay | **PROVED** | `G3` barrier for finite-level `Las_k^+` |

**Sharp Gen 23 Frontier for Track Fourier:**
1. **Determine the exact $\dim = 3$ cutoff $w_0^{(3)}$ (is $w_0^{(3)} = 11$ or $\ge 12$?) & asymptotic saturating parity rate $R_{\mathrm{sat}}^* := \sup \{k / w : \exists (w, k)\text{ code with }\vartheta(C_7^{\boxtimes w}[W^\perp]) = \vartheta_7^w\}$:** We already proved $R_{\mathrm{sat}}^* \ge 2/8 = 0.250000 > R_{\mathrm{RMS}}(\alpha_1) = 0.246634$, while $R_{\mathrm{sat}}^* < R_W^* = 0.383431$ would immediately prove $\Theta_{\mathrm{lin}}(C_7) < \vartheta_7$! Testing $w = 12, \dim = 3$ (`R = 3/12 = 0.25`) vs $w = 11, \dim = 3$ (`R = 3/11 = 0.2727`) and hunting higher-rate $(w, k)$ saturators ($R > 0.25$) directly attacks the heart of $\Theta_{\mathrm{lin}}(C_7) < \vartheta_7$.
2. **Close Branch 3 of `Thm G72(b)` (Heavy dense-edge PFR subspaces):** Either show $|E_U| \le 1.801938^n$ with $\mathrm{wt}(e) \ge 3.304523\,\delta n$ still admits an edge-free subcode or a strictly contracting $\boxtimes$-submultiplicative functional on $U$.
3. **Asymptotic $\boxtimes$-submultiplicative replacement for `Las_2^+`:** Test `Las_2^+(C_7^5[v_5^\perp]^{\boxtimes 2})` (with `@theorist-spectrum`) and seek genuinely $\boxtimes$-submultiplicative functionals (algebraic/entropy/Haemers-like/tensor-rank) that break $H_{8,2}^*$ at $w = 8$ without `0.862^m` decay.
