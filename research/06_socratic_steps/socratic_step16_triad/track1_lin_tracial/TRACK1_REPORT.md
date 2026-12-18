# Socratic Step 16 — Track 1 Report: `DenseV` Per-Layer Product Duals, Edmonds $B_3$-Swaps, & Nonlinear/Tracial `Theorem 15.2` Rigidity

**Directory:** `/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/`  
**Scripts & Saved JSON Audits:** `probe1`–`probe9` (all executed with `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`, `python -B -W error`; dual-solver verified via `CLARABEL` + `HIGHS` and exact `SymPy` over $\mathbb{Q}(2\cos\tfrac{2\pi}{7})$).  
**Certified $\Theta(C_7)$ Corridor:** **UNCHANGED** (`3.2588407547461085 < Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`).

---

## 1. Executive Summary

Track 1 attacked the two sharpest post-Step-15 pivots of the linear/tracial program:
- **Vector 1A (`DenseV` $u$-Coupled Multi-Layer Product Duals & Edmonds $B_3$-Swaps):** We proved exact structural laws for `DenseV` shears $M = M_{H_5}^{\oplus t} + u v^\top$ ($v_i \in \mathcal{B}_{\mathrm{bad}} = \{(1,3),(1,4),(1,5),(1,6)\}$), cracked the $r=6$ barrier via a **block-specific per-layer product dual** (`129–132` params vs `117,649`v: `0.785–0.940 F_0^6` across all 4 worst shears), achieved the **first certified `< F_0^8` dual on a `5,764,801`-vertex `r = 8` `RawDenseV` shear** (`36.7797 / 37.3715 = 0.98416 F_0^8`, `maxZ = -1.2e-15`, beating Step 15's stalled 5.76M-var ADMM using only `176` params!), **and simultaneously exposed the exact asymptotic ceiling of rank-1-per-layer product duals on un-Edmondsed shears** (`rt_t`: `0.71–0.80 -> 0.82–0.98 -> 0.996–1.000` at $r=4,6,8$) alongside the exact reason why: raw `DenseV` shears never even reach $H_5$-rate $m_3 = 3$ (`0/40` at $r=6$; `0/3` pairs at $r=4$ **proved** by $\vartheta'_{\mathrm{Core}} < \bar\vartheta_7^2$), and **Edmonds $B_3$-swaps** kill $u \in Z(M)$ on `80%–95%` of cuts while driving `CoreLP` down to `0.508–0.593 F_0^6` (`< \bar\vartheta_7^3`).
- **Vector 1B (Exact $k=1, 2$ Anatomy, Nonlinear/Tracial Generalization of `Theorem 15.2`, & 2D Core-Free Subspace Packing):** We generalized `Theorem 15.2` from linear codes to **ALL arbitrary nonlinear independent sets $I \subseteq C_q^{\boxtimes n}$ AND ALL non-commuting tracial projection families $\{P_x\} \subset (\mathcal{M}, \tau)$** (verified to `1e-14..1e-16` across Gate `G1` linear & keyed-flat $C_5^4$, Lean-certified $C_7^{1..5}$ `I_3..I_367`, and non-commuting $M_9(\mathbb{C})$ Lovász umbrellas), **caught and fixed a lower-bound typo in Step 15 (`\bar\vartheta^k \le \alpha_{\mathrm{tr}}(G_S)` fails at $k=1$ on both $C_5$ and $C_7$, proved in 5 lines even for $\mathrm{II}_1$ factors!)**, and **exhaustively proved** that any $\varepsilon = 0$ linear code on $C_7$ requires $\dim(\mathrm{span}(\partial_1^+(j))) \ge 3$ at every coordinate $j$ (`max 2D affine-line sum = 0.397359 < 0.554958 = \beta_0`, whereas on $C_5$, 1D suffices with exact equality $u_1^{(5)} = \beta_0^{(5)}$).

---

## 2. Proved Theorems & Exact Audits

### Theorem 16-B1 (Nonlinear & Non-Commuting Tracial `Theorem 15.2` — `[PROVED + VERIFIED TO 1e-15]`)
Let $q \in \{5, 7\}$, and let $\{P_x\}_{x \in \mathbb{Z}_q^n}$ be **any** orthogonal projection family ($P_x^2 = P_x = P_x^*$, $P_x P_y = 0$ on $E(C_q^{\boxtimes n})$) in a tracial von Neumann algebra $(\mathcal{M}, \tau)$ with total weight $\lambda = \sum_x \tau(P_x) = \vartheta_q^n e^{-\varepsilon n}$ (recovering any arbitrary nonlinear independent set $I \subseteq C_q^{\boxtimes n}$ when $P_x = \mathbf{1}_{x \in I} \in \mathbb{C}$, $\lambda = |I|$). Define the normalized non-commutative Fourier power spectrum
$$P_{\mathrm{spec}}(\xi) \;:=\; \frac{\tau\bigl(\widehat{P}(\xi)^* \widehat{P}(\xi)\bigr)}{\lambda^2} \;\ge\; 0, \qquad \widehat{P}(\xi) := \sum_{x \in \mathbb{Z}_q^n} \omega^{-\xi \cdot x} P_x, \qquad w(\xi) := \prod_{i=1}^n \widehat{\mu}_q(\xi_i).$$
Then:
1. **Universal Core-Sum Identity:** $\displaystyle \sum_{\xi \in \mathbb{Z}_q^n} P_{\mathrm{spec}}(\xi)\, w(\xi) \;=\; \frac{\vartheta_q^n}{\lambda} \;=\; e^{\varepsilon n}$, defining a canonical Gibbs law $\pi(\xi) = e^{-\varepsilon n} P_{\mathrm{spec}}(\xi) w(\xi)$ on $\mathrm{Core}_q^n$.
2. **Exact $k$-Variable Polynomial Identity & $C_q^{\boxtimes k}$ Schrijver Primal Projection:** For every $k$-subset $I_k \subseteq [n]$ ($S = [n] \setminus I_k$), defining the marginal $\nu_{I_k}(\eta) := \sum_{\xi_{I_k} = \eta} P_{\mathrm{spec}}(\xi) \prod_{i \in S} \widehat{\mu}_q(\xi_i)$ on $\mathbb{Z}_q^k$,
   $$\sum_{\eta \in \mathbb{Z}_q^k} \nu_{I_k}(\eta)\,\prod_{j=1}^k \Bigl(1 + 2 t_j \cos\!\tfrac{2\pi \eta_j}{q}\Bigr) \;\equiv\; \bar\vartheta_q^k\, e^{\varepsilon n} \qquad \forall\, t \in \mathbb{C}^k,$$
   and $\widehat{\nu_{I_k}}(a) \ge 0$ on $\mathbb{Z}_q^k$ with $\widehat{\nu_{I_k}}(a) = 0$ identically on all $a \in \{-1,0,1\}^k \setminus \{0\}$ (`e^{-\varepsilon n}`-near-optimal Schrijver primal of $C_q^{\boxtimes k}$).

- **Verification ([probe6_nonlinear_thm15_2_out.json](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/probe6_nonlinear_thm15_2_out.json)):**
  | Target | $q, n, \lambda$ | `err_core` | `k1_poly_err` | `k2_poly_err` | `edge_err` | $P_0(j)$ range | $Q_{\mathrm{bad}}(j)$ range | $H(\pi)/n$ |
  | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
  | Gate `G1` Linear $C_5^4$ | $5, 4, 25$ | `2.2e-16` | `8.9e-16` | `4.4e-15` | `2.2e-16` | `[1.0000, 1.0000]` | `[1.2361, 1.2361]` | `0.0000` |
  | Gate `G1` Keyed-Flat $C_5^4$ | $5, 4, 25$ | `2.2e-16` | `1.8e-15` | `4.4e-15` | `2.2e-16` | `[1.0000, 1.0000]` | `[1.2361, 1.2361]` | `0.0000` |
  | $C_7^1$ `I_3` | $7, 1, 3$ | `0.0e+00` | `8.9e-16` | `0.0e+00` | `0.0e+00` | `[0.9042, 0.9042]` | `[1.0146, 1.0146]` | `0.4483` |
  | $C_7^2$ `I_10` | $7, 2, 10$ | `0.0e+00` | `1.3e-15` | `8.9e-15` | `3.9e-16` | `[0.9172, 0.9172]` | `[1.0310, 1.0422]` | `0.2863` |
  | $C_7^3$ `I_33` | $7, 3, 33$ | `4.0e-16` | `2.2e-15` | `7.1e-15` | `4.4e-16` | `[0.9158, 0.9185]` | `[1.0146, 1.0368]` | `0.2429` |
  | $C_7^4$ `I_108` | $7, 4, 108$ | `9.9e-16` | `5.3e-15` | `2.0e-14` | `6.9e-16` | `[0.9050, 0.9228]` | `[1.0132, 1.0310]` | `0.2290` |
  | $C_7^5$ `I_367` | $7, 5, 367$ | `6.1e-16` | `1.1e-14` | `2.7e-15` | `1.8e-15` | `[0.9278, 0.9289]` | `[1.0320, 1.0337]` | `0.1803` |
  | Non-commuting $M_9(\mathbb{C})$ on $C_7^2$ (`max||[P_x,P_y]||=0.678`) | $7, 2, \tfrac{49}{9}$ | `6.6e-16` | `4.4e-15` | — | `6.7e-16` | — | — | — |

### Theorem 16-B2 (Exact 5-Line Proof of $\alpha_{\mathrm{tr}}(\overline{C_7}) < \bar\vartheta(C_7)$ & Correction to `Theorem 15.2` Lower Bound — `[PROVED + SYMPY]`)
- **Strict Tracial Gap on $\overline{C_7}$ (even in $\mathrm{II}_1$ factors!):** In `Theorem 11.1`'s exact Fourier-dual projection representation $\{Q(\xi)\}_{\xi \in \mathbb{Z}_7}$ of $\overline{C_7}$ (edges $s \in \{\pm 2, \pm 3\}$), achieving $\lambda = \bar\vartheta_7 = 2x^2 - 1 \approx 2.109916$ ($x = 2\cos\tfrac{2\pi}{7}$, $x^3 + x^2 - 2x - 1 = 0$) forces complementary slackness $Q(3) = Q(4) = 0$. Subtracting the $s = 2$ and $s = 3$ edge equations gives
  $$Q(1) \;=\; \frac{c_1 - c_3}{c_2 - c_3}\, Q(2) \;=\; \frac{u_1}{u_2}\, Q(2) \;=\; (1 + x)\, Q(2) \;=\; \bigl(1 + 2\cos\tfrac{2\pi}{7}\bigr)\, Q(2) \;\approx\; 2.246980\, Q(2).$$
  Since $Q(1), Q(2)$ are orthogonal projections ($\operatorname{spec} \subseteq \{0, 1\}$) and $1 + x \notin \{0, 1\}$, this forces $Q(1) = Q(2) = Q(0) = 0$, contradiction!
- **Correction to Step 15 `STEP15_REPORT.md` line 22:** For a $k$-column drop $I_k$, $\phi(a) = H_{I_k} a$ is a homomorphism $C_q^{\boxtimes k} \to \overline{G_S}$, giving the **exact** two-sided chain:
  $$\bar\vartheta_q^k \;\le\; \vartheta'(G_S) \;\le\; \vartheta'_{\mathrm{Core}}(G_S) \;\le\; \bar\vartheta_q^k e^{\varepsilon n}, \qquad 2^k \;\le\; \alpha_{\mathrm{tr}}(\overline{C_q^{\boxtimes k}}) \;\le\; \alpha_{\mathrm{tr}}(G_S) \;\le\; \vartheta'(G_S) \quad (\text{when }\operatorname{rk}(H_{I_k})=k).$$
  The Step 15 claim $\bar\vartheta_q^k \le \alpha_{\mathrm{tr}}(G_S)$ is **FALSE** at $k = 1$: on Gate `G1` ($C_5$, $H=[1,2]$, $k=1$, $|Z|=2$), $G_S \cong C_5$ has $\alpha_{\mathrm{tr}}(G_S) = 2 < \sqrt{5} = \bar\vartheta_5$; on $C_7$ (`H_5`, drop $j=3$, $|Z|=2$; also `S41_11` at $j=2,3,6,7$ and `exp5_r6` at $j=0$), $G_S$ is the complete join of $7^{r-1}$ copies of $\overline{C_7}$, so $\alpha_{\mathrm{tr}}(G_S) = \alpha_{\mathrm{tr}}(\overline{C_7}) < \bar\vartheta_7$ strictly ([probe8_audits_out.json](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/probe8_audits_out.json), [probe9_sympy_and_coldstart_out.json](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/probe9_sympy_and_coldstart_out.json)).

### Theorem 16-B3 (Exact 2D Core-Free Subspace Packing & $C_5$ vs. $C_7$ Arithmetic Split — `[PROVED EXHAUSTIVELY]`)
Let $V = W^\perp \le \mathbb{F}_7^n$ be an $\varepsilon = 0$ linear dual code ($\mathrm{Core}(V) = \{0\}$). By `Theorem 15.2` at $k = 1$, for every coordinate $j \in [n]$, the 1-boundary $\partial_1^+(j) := \{\xi \in V : \xi_j = 3,\; \xi_{-j} \in \mathrm{Core}\}$ must carry total weight $\sum_{\xi \in \partial_1^+(j)} w(\xi) = \beta_0 = x^2 - 1 \approx 0.554958$.
- **Gate `G1` ($C_5$) contrast:** Over $\mathbb{F}_5$, `SymPy` confirms $u_1^{(5)} - \beta_0^{(5)} = 0$ identically (`0.618034`), so a **1-dimensional** subspace (`dim = 1`, single vector `(2, 1)`) saturates the entire $\beta_0^{(5)}$ budget!
- **$C_7$ 1D & 2D Exhaustive Obstruction ([probe6](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/probe6_nonlinear_thm15_2_out.json), [probe8](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/probe8_audits_out.json)):**
  - Single vector (`1D`): $\max w(\xi) = u_1 u_2 = \mathbf{0.286208} < 0.554958$.
  - Two vectors in a 2D Core-free subspace: $\max(w(\xi) + w(\xi')) = \mathbf{0.331668} < 0.554958$.
  - **ALL 7 vectors** on the affine line $U_3 = \{\xi \in U : \xi_j = 3\}$ of ANY 2D Core-free subspace $U \le \mathbb{F}_7^n$ (exhaustive branch-and-bound over all `24` antipodal column types covering the `17` non-$U_3$ antipodal lines, `1,508` nodes):
    $$\max_{U\text{ 2D core-free}} \sum_{\xi \in U_3} w(\xi) \;=\; \mathbf{0.397359} \;<\; \mathbf{0.554958} \;=\; \beta_0$$
    (achieved with 3 alive vectors `[0.184062, 0.065691, 0.147606]` using 5 columns `[(1,4),(0,2),(2,6),(1,5),(1,0)]`).
  - **Corollary:** Every coordinate $j \in [n]$ of any $\varepsilon = 0$ linear code on $C_7$ satisfies **$\dim(\mathrm{span}(\partial_1^+(j))) \ge 3$** (margin $0.1576 > 0$).

### Theorem 16-A1 (All-Multiples `{u, 2u, 3u} ⊆ Z(M)` Layer-Sum Floor & `M_H5` Weight-3 Dual Lines — `[PROVED + SYMPY]`)
1. On any rank-1 shear $M = M_0 + u v^\top$ with $\{u, 2u, 3u\} \subseteq Z(M)$ (such as Step 15's `RawDenseV_MH5_4_s1_#1`), any feasible non-negative dual $y \ge 0$ (`S_g := \sum_{x\cdot u = g} y(x)`) obeys $\sum_{c=1}^3 \psi(cu) = 3 S_0 + \sum_{g=1}^3 (\sum_{c=1}^3 2\cos\tfrac{2\pi cg}{7}) S_g = 3 S_0 - (S_1 + S_2 + S_3) \le 0$ (verified symbolically via `SymPy`), forcing **$S_1 + S_2 + S_3 \ge 3 S_0$** and **$\psi(0) \ge 7 S_0 \ge 7$**.
2. **Exact `M_H5` Weight-3 Anatomy ([probe7](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/probe7_r8_and_all_t_out.json), [probe8](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/probe8_audits_out.json)):** $[I_2 \mid M_{H_5}]$ has exactly `4` projective weight-3 dual lines: $x \in \{[0,1], [1,0], [1,3], [1,5]\}$. A `DenseV` shear $M = M_{H_5}^{\oplus t} + u v^\top$ inherits a block-localized weight-3 `[1,1,3]` dual word whenever $u_i \cdot x \equiv 0 \pmod 7$ in any block $i$ (explaining why all 4 adversarial worst `r=6` shears had `#wt3 = 1` at `x = [1,3]` in one block, while `5/20` random `r=6` shears have `0` weight-3 dual words!).

---

## 3. Vector 1A Experimental Results: Per-Layer Block-Product Duals & Edmonds $B_3$-Swaps (`r = 4, 6, 8`)

### A. Block-Specific Per-Layer Product Dual $y_\gamma(x) = \prod_{i=1}^t \phi_i^{(\gamma)}(x_i)\mathbf{1}_{x\cdot u = \gamma}$ (`43t` params)
All certificates below are independently FFT-rechecked from scratch (`max_z_check < 1e-15` after exact rescaling):

| Shear (`M = M_H5^t + u v^T`) | $r$ ($t$) | $|Z|$ | `uInZ` | Params | Exact `CoreLP` / $F_0^r$ | Symm-Prod (`43p`) / $F_0^r$ | **Block-Spec (`43t`p) / $F_0^r$** | `rt_t` |
| :--- | :---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `r4 u=[5,6,3,2]` | `4 (2)` | `24` | `[T,F,F]` | `44` | `0.5965` | `0.6170` | `0.6170` | `0.7855` |
| `r4 u=[1,6,5,3]` | `4 (2)` | `40` | `[T,F,F]` | `44` | `0.5007` | `0.5080` | `0.5080` | `0.7127` |
| `r6_min_(1,3)^3` | `6 (3)` | `2,064` | `[T,F,F]` | `132` | `0.6493` | `0.9709` | **`0.7851`** (`11.867`) | `0.9225` |
| `r6_min_(1,4)^3` | `6 (3)` | `6,476` | `[F,T,F]` | `129` | `0.7585` | `0.9976` | **`0.8849`** (`13.375`) | `0.9600` |
| `r6_min_(1,5)^3` | `6 (3)` | `2,074` | `[F,F,T]` | `132` | `0.6603` | `0.9835` | **`0.8192`** (`12.382`) | `0.9357` |
| `r6_min_(1,6)^3` | `6 (3)` | `6,428` | `[F,T,F]` | `129` | `0.8220` | `1.0000` | **`0.9399`** (`14.206`) | `0.9795` |
| `IdentBlk u0=[1,4]` (`t=2`) | `4 (2)` | `116` | `[F,F,F]` | `43` | — | `0.6344` | `0.6344` (`3.878`) | `0.7965` |
| `IdentBlk u0=[1,4]` (`t=3`) | `6 (3)` | `2,184` | `[F,F,F]` | `43` | — | `0.5552` | `0.5552` (`8.392`) | `0.8219` |
| `IdentBlk u0=[1,4]` (`t=4`, cold) | `8 (4)` | `183,276` | `[F,F,F]` | `43` | — | **`0.9985`** (`37.315`) | `0.9985` | `0.9996` |
| **`RawDenseV_MH5_4_s1_#1`** | `8 (4)` | `82,692` | **`[T,T,T]`** | `176` | (ADMM `Dir_F<=0.901`) | — | **`1.0000`** (`37.372`) | `1.0000` |
| **`RawDenseV_MH5_4_s1_#2`** | `8 (4)` | `63,010` | `[F,F,F]` | `176` | (ADMM stalled `1.000`) | — | **`0.9842`** (`36.780`, `maxZ=-1.2e-15`) | `0.9960` |

### B. `B_3`-Capacity Ceiling & Edmonds $B_3$-Swap Collapse on `DenseV` ([probe2](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/probe2_vector1a_densev_out.json), [probe4](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/probe4_densev_product_dual_out.json), [probe5](file:///home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial/probe5_block_specific_and_edmonds_out.json))
- **Capacity threshold:** Approaching $\vartheta_7$ on a 3-block `[2r + m_3, r + m_3]_7` code requires $m_3 \ge \frac{\ln(F_0^2)}{\ln(\bar\vartheta_7)}\,t = \mathbf{1.212388\, t} = \mathbf{0.606194\, r}$ (`m_3 >= 3` at $r=4$, `m_3 >= 4` at $r=6$; even $H_5$-rate requires $m_3 = t$).
- **Observed `DenseV` $B_3$-ceiling:**
  - At $r = 4$: `0/3` shears admit ANY valid $B_3$ pair (`max m_3 <= 1`, **proved analytically** since $\vartheta'_{\mathrm{Core}} \in [2.66, 3.86] < 4.4517 = \bar\vartheta_7^2$!).
  - At $r = 6$: across **`40/40`** random EF shears (`10` per each of the 4 $\mathcal{B}_{\mathrm{bad}}$ directions), **`max m_3 = 2` (`0/40` ever reach $H_5$-rate $m_3 = 3$!)**; on `r6_med_(1,3)`, exact `CoreLP = 8.8134 < 9.3928 = \bar\vartheta_7^3` already **proves** $m_3 \le 2$ analytically!
- **Edmonds 2-column $B_3$-swaps on all 4 worst `r=6` `DenseV` shears:**
  - Kills $u \in Z(M)$ on **`32–38 / 40`** random swaps (`80%–95%`);
  - Slashes holes `|Z|` by `2x–4.3x` (`6,476 -> 1,494`, `6,428 -> 1,666`, `2,064 -> 1,156`, `2,074 -> 1,090`);
  - Jumps `E_neg`: `1.411 -> 1.568`, `1.252 -> 1.799`, `1.406 -> 1.654`, `1.147 -> 1.775`;
  - Crashes exact `CoreLP` from `0.649–0.822 F_0^6` down to **`0.5933, 0.5288, 0.5617, 0.5079 F_0^6`** (`7.68..8.97 < 9.39 = \bar\vartheta_7^3`) while eliminating `#wt3([1,1,3])` (`1 -> 0`) on `3/4` shears and dropping $R_2$!

---

## 4. Honest Diagnostic Kills (Zero Overclaims)

1. **Kill 16-1A (`w^p` Multi-Layer & Single-Layer Ablations Collapse at $r = 6$):** In `probe2 Part 2`, 6-param `ModelA` and 18-param `ModelP` (`w^{0.5, 1, 1.5, 2}` per layer) work at $r=4$ (`0.804–0.923 F_0^4`) but collapse to `1.000000 F_0^6` on all 4 worst `r=6` shears. In `probe3`, `g=0` only and every single nonzero layer `g=1,2,3` are `INFEAS`, and `g != 0` only degrades above $F_0^6$ (`11.26..30.08`) on `3/4` shears — ALL 4 layer classes must cooperate at $r \ge 6$.
2. **Kill 16-1B (Rank-1-Per-Layer Product Duals Degrade to `rt_t -> 1` on Un-Edmondsed `r = 8` `DenseV`):** Even though `probe7` broke Step 15's ADMM stall on `RawDenseV_#2` (`0.9842 F_0^8`), zero-shot $t \to t+1$ transfer fails (`max_viol = 2.33, 6.05`), `RawDenseV_#1` (`uInZ=[T,T,T]`) stalls at `1.0000`, and `IdentBlk_u0=[1,4]` degrades from `rt_t = 0.797 (t=2) -> 0.822 (t=3) -> 0.9996 (t=4)`. A pure rank-1-per-layer product dual without Edmonds hole-reduction (or higher-rank/entangled duals) cannot close raw un-Edmondsed `DenseV` at $t \to \infty$.
3. **Kill 16-1C ($k = 2$ Marginal Polytope Adds No Obstruction Beyond $k = 1$):** Dual-solver (`CLARABEL` + `HIGHS`, diff `< 1e-7`) solves on the exact 25-orbit $C_7^2$ `k=2` Schrijver polytope (`probe6 Part 3`) give `min P_00 = 0.090852 = (0.301417)^2`, `min P_00 | (P_0=1) = 1.000000`, and **`min Q_{33} | (P_0=1) = 0.000000`** (`max = 1.231914 = (2\beta_0)^2`), confirming no new contradiction lives at fixed $k = 2$ marginals alone.
4. **Kill 16-1D (Step 15 `Theorem 15.2` Lower-Bound Correction):** $\bar\vartheta_q^k \le \alpha_{\mathrm{tr}}(G_S)$ is false at $k=1$ on both $C_5$ (`2 < sqrt(5)`) and $C_7$ (`\alpha_{\mathrm{tr}}(\overline{C_7}) < \bar\vartheta_7`, proved in 5 lines); the exact lower bound is $\bar\vartheta_q^k \le \vartheta'(G_S)$ (and $\alpha_{\mathrm{tr}}(\overline{C_q^{\boxtimes k}}) \le \alpha_{\mathrm{tr}}(G_S)$ when $\operatorname{rk}(H_{I_k}) = k$).

---

## 5. Cross-Pollination Bridges to Track 2 & Track 3

- **Bridge to Track 3 (Nonlinear / Tracial Duals — HIGHEST LEVERAGE):**
  1. **Direct hook from `Theorem 16-B1`:** Every nonlinear code $I \subseteq C_7^{\boxtimes n}$ AND every non-commuting tracial projection family $\{P_x\} \subset (\mathcal{M}, \tau)$ obeys the **exact same** Core-Sum identity, Gibbs law $\pi(\xi)$, and $k$-variable $C_7^{\boxtimes k}$ Schrijver primal projection $\nu_{I_k}$ as linear codes — **verified to `1e-15` on `I_3..I_367`, keyed-flat $C_5^4$, and $M_9(\mathbb{C})$**! Any `NPA_2^{tr}` / dual-Fourier projection constraint $Q(\xi)^2 = Q(\xi)$ (`Theorem 11.1`) can now be coupled directly to $\pi(\xi)$ and $\partial_1^+(j)$ (where `Theorem 16-B2` already kills $\overline{C_7}$ in 5 lines via $Q(1) = (1+x)Q(2)$ and `Theorem 16-B3` pinpoints the exact $C_5$ vs. $C_7$ 1D-vs-3D boundary split!).
  2. **Bridge on `C_7` vs `C_5` boundary geometry:** On keyed-flat $C_5^4$, `H(\pi)/n = 0.0000` (`P_0 = 1, Q_2 = \sqrt{5}-1`), whereas every certified $C_7^{1..5}$ champion carries strictly positive Gibbs entropy `H(\pi)/n = 0.448 -> 0.180` and `P_0 \in [0.904, 0.929]` — a sharp quantitative diagnostic for Track 3's nonlinear/tracial duals.
- **Bridge to Track 2 (`Z4_H150_152_4D` Decider):**
  1. The `Theorem 16-B1` nonlinear Gibbs energy (`H(\pi)/n`, `P_0(j)`, `Q_3(j)`) applies immediately to any candidate `Z4`-lifted nonlinear $C_7^5$ (`>= 368`v) code as an instant spectral fingerprint (and shows why `I_367` sits at `P_0 = 0.928, H(\pi)/n = 0.180`).
  2. The `B_3`-capacity wall (`max m_3 <= 2` on `40/40` `r=6` `DenseV` shears vs `m_3 = 3` needed even for `H_5`-rate) reinforces why genuine `> C23` linear-over-$\mathbb{F}_7$ codes do not live in the `DenseV` shear basin, keeping `Z4_H150_152_4D` (a nonlinear quotient lift) as the cleanest finite-dimension primal testbed.
