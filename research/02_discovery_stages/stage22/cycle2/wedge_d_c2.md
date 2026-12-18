# Wedge D Report — Stage 22 Cycle 2
**Role:** `discrete-ub-inventor` (Discrete `{0,1}`-Integrality, 3-Point Lasserre / Conditioned-SDP Escapes, Bispectrum Physics & Novel Non-Conic UB Synthesis)  
**Primary Open Problem:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower`, `LovaszC7`) — *unchanged (no `[breakthrough]` claimed).*  
**Self-Audit Status:** **`6/6 PASS, 0 FAIL`** in `7.78s` via independent zero-shared-code verifier [`wedge_d/wd_c2_verify_all.py`](wedge_d/wd_c2_verify_all.py) $\to$ [`wedge_d/wd_c2_verify_all_out.json`](wedge_d/wd_c2_verify_all_out.json).

---

## 1. Executive Summary of Cycle 2 Discoveries

1. **Razor-Sharp $d = 4$ Lasserre Phase Boundary (`Las_{1.5}(C_7^4) = 119.536709 < 121.152193 = \vartheta(C_7)^4`):**
   - Using an exact 19-block $B_4$ Artin–Wedderburn block-diagonalization (`max_blk = 58`, independently matching Wedge C's exact `3,130` $S_3 \times B_4$ independent-triple orbits), we solved **full $S_3 \times B_4$-symmetric `Las_{1.5}(C_7^d)`** for $d = 1, 2, 3, 4$ ([`wd_c2_las15_full_b4.py`](wedge_d/wd_c2_las15_full_b4.py), [`wd_c2_las15_c74_clq_and_dual.py`](wedge_d/wd_c2_las15_c74_clq_and_dual.py)):
     - **`Las_{1.5}(C_7^4)` (`P_3 >= 0`)**: **`119.536709`** (`status = optimal`, rigorous dual-certified UB **`<= 119.53670909`**, gap **`1.615484`** below $\vartheta(C_7)^4 = 121.15219321$, `max_leak = 0.408`). Adding all 2-point $2^4$-cliques leaves the bound unchanged to `3e-7` (`119.53670898`).
     - **`Las_{1.5}(C_7^4)` WITHOUT `P_3 >= 0`**: **`119.939509`** (gap `1.212685` below $\vartheta^4$).
     - **Cycle 1 zero-leakage witness `q_4` CERTIFIED INFEASIBLE** for $S_3 \times B_4$ 3-point PSD extension: max min-eigenvalue margin **`s* = -0.003245 < 0`** with `P_3 >= 0` and **`s* = -0.002803 < 0`** even without `P_3 >= 0`!
     - **Dual $B_4$-Irrep Attribution:** **`89.7%`** of the dual certificate trace sits on **non-trivial $B_4$-irreps**, led by odd-parity vector `k=1:(3)xtriv` (`tr(Z) = 530.24`), even shear `k=0:(3,1)xtriv` (`448.67`), mixed odd-shear `k=1:(2,1)xtriv` (`353.66`), and 2-odd `k=2:(2)x(2)` (`230.76`) vs trivial `k=0:(4)xtriv` (`204.15`).
   - **Exact Sharp Boundary vs `1 + theta` & Wedge C's `SA_3` Certificate:**
     - Without $S_3$-symmetry, **1-vertex-conditioned Lovász $\vartheta$ COLLAPSES at $d = 4$** on **BOTH** primal and Fourier-dual graphs ([`wd_c2_b4_theta_cond.py`](wedge_d/wd_c2_b4_theta_cond.py)): `1 + theta(C_7^4 \ N[0]) = 121.1522 = theta(C_7)^4` AND `1 + theta((C_7^c)^4 \ N[0]) = 19.81805 = theta(C_7^c)^4` (after staying strictly below at $d = 1, 2, 3$!).
     - Combined with Wedge C's zero-float $\mathbb{Q}(\cos\pi/7)$ `P_3` certificate proving `SA_3 + ALL 3-pt 2^{4k}-cliques + 3-pt MET + 2-pt PSD + trivial B_4-irrep PSD = theta(C_7)^{4k}`, the **EXACT knife** separating $d = 4$ from $\vartheta(C_7)^4$ is **non-trivial $B_4$-irrep 3-point PSD coupled with $S_3$-symmetry**.
   - **Asymptotic Warning:** `Las_{1.5}(C_7^d) / theta(C_7)^d = 0.90425, 0.93218, 0.96194, 0.98667` ($d$-th root `3.0000 -> 3.2032 -> 3.2750 -> 3.3065`), non-$\boxtimes$-submultiplicative and violating `W32.3` (`Las_{1.5}(C_7^c) = 2.000 < 2.1099`).

2. **Two Universal Structural Theorems (`Thm D1-KCOND` & `Thm D1-3PT-DUAL`) + Exhaustive `C_7^3` & `W_196` 2-Vertex Conditioned Schrijver Suite:**
   - **`Thm D1-KCOND` (4-line proof, Lean-ready):** For ANY vertex-transitive $G$ ($|V| = n$, $|N[0]| = \Delta_0$) and ANY $k$-independent set $I$ with $|N[I]| < n$, $Y^* \succeq \frac{\vartheta'(G)}{n^2} J$ forces
     $$k + \vartheta'(G \setminus N[I]) \;\ge\; k + \left(1 - \frac{|N[I]|}{n}\right)\vartheta'(G) \;\ge\; k + \left(1 - \frac{k\Delta_0}{n}\right)\vartheta'(G)$$
     (and identically for `SDP_{CLQ+MET+SUB}`!). Immediate corollaries:
     - **Unconditional $d=4$ barrier:** `2 + theta'(C_7^4 \ (N[0] u N[u])) >= 114.9778 > 112` for **EVERY** $u \notin N[0]$, and **`>= 116.3402 > 112`** at $u = (0,0,0,2)$ — ruling out 2-vertex conditioned Schrijver (even with all cliques/MET/odd holes) for proving $\alpha(C_7^4) \le 112$!
     - **Exponential-$k$ asymptotic collapse:** For EVERY $k(d) = o((7/3)^d) = o(2.333^d)$, $(k + \max_{|I|=k} \vartheta'(C_7^{\boxtimes d} \setminus N[I]))^{1/d} \to \vartheta(C_7)$.
   - **`Thm D1-3PT-DUAL` (Lean-ready):** Any $S_3$-symmetric 3-point PSD matrix $M^{(0)} \succeq 0$ achieving $\vartheta(C_7)^d$ (even without $M^{(0)} \ge 0$) forces $\widehat{M^{(0)}}(a, b) = 0$ whenever $a, b,$ or $a - b \in B_d \setminus \{0\}$, yielding a valid primal Lovász matrix for $(C_7^c)^{\boxtimes d} \setminus N[0]$ of value $\vartheta(C_7^c)^d - 1$ — instantly proving `Las_{1.5}(C_7^d) < theta(C_7)^d` for $d = 1, 2, 3$ without nonnegativity, while passing its necessary threshold at $d = 4$.
   - **Exhaustive Dual-Certified 2-Vertex Conditioned Schrijver (`wd_c2_w196_and_2vtx_cond.py`):**
     - `C_7^2` (`7/7` orbits): `2 + max theta <= 10.476126` (`u=(1,2)`), `2 + max theta' <= 10.406051` (`u=(1,3)`).
     - `C_7^3` (`16/16` orbits): `2 + max theta <= 36.282338` (`u=(0,1,2)`), `2 + max theta' <= 36.077424` (`u=(1,1,2)`).
     - **`W_196`** (`196`v, 14-regular, **`226/226`** exact $\mathrm{Aut}(W_{196})$ pair orbits): `1 + max theta' <= 35.807006` (`r=0: 35.725623`, `r=1: 35.807006`), **`2 + max theta' <= 35.430335`** (`primal = 35.430327` at `u=(1,0,0), v=(1,2,6)`, layers `[1,2]`, `m=170`; min across 226 orbits `34.566282`; vs $\vartheta'_{\mathrm{clq}}(W_{196}) = 35.327$ and $\alpha(W_{196}) = 32$).

3. **Resolution of the `1.84x -> 3.12x -> 16.6x` Coherent Bispectrum Mystery & Spatial $V_S(x)$ Quantization (`wd_c2_bispectrum_and_vs_quant.py`):**
   - Decomposing $|C_{33}(k)|^2 = I_{33}(k) + \Phi_{33}(k)$ across `11` verified witnesses (`d = 1..6`) proves the magnitude-only incoherent term stays **strictly below** flat random-phase (`I_{33}/flat_Z3 = 0.73x..0.97x < 1` for all `d = 1..6`), while pure phase-locking `C_{33}/I_{33}` grows `0.94x -> 1.25x -> 2.65x -> 4.01x -> 16.73x–18.24x` (`37.0x` on linear code $L_{343}$).
   - **Exact First-Principles Explanation:** Writing $\mathbf{1}_S = f_0 + f_3$ gives $C_{33}(k) = F_S(k) - 2C_{03}(k) - C_{00}(k)$ on $B_d \setminus \{0\}$. For a hypothetical zero-leakage set ($f_0 \equiv \rho$), $C_{33} \equiv 0$; for real ISs with $\mathcal{L}_d \approx 0.10..0.20$, $\|C_{33}\|_{\Gamma}^2 / M^2 \approx (0.85..0.94)\mathcal{L}_d$, automatically magnifying over $(\vartheta/7)^d = 0.474^d$ by $\mathcal{L}_d (7/\vartheta)^d \approx \mathcal{L}_d (2.11)^d$.
   - Exact Spatial Conservation Law $M/\vartheta^d + E_{\mathrm{spatial}} + E_{\mathrm{spectral}} = 1$ holds to `< 1e-11`: `E_spatial` stays `0.017–0.052` (`19%–63%` of Lovász deficit) even though single-point Galois quantization floors $\delta_{\min}(d)$ (`|N(1-V_S)| = 1`) decay `0.1099 (d=1) -> 0.0761 (d=2) -> 0.00836 (d=3) -> 0.0005 (d=6)` and Poisson shot-noise variance decays as $(\vartheta(1+2b_7^2)/7)^d = 0.766^d$.

4. **D2 Novel Non-Conic / Non-PSD Upper Bounds & Diagnostic Gauntlet (`wd_c2_d2_nonconic_gauntlet.py`):**
   - **`Thm D2-NONPSD-QV` (Shifted Non-PSD Quantized Dual-Potential Bound, Lean-ready):** Completely escapes the PSD cone (`lambda_min(W) < 0` allowed!) via $W^2 \preceq (\lambda_{\max}+\lambda_{\min})W - \lambda_{\max}\lambda_{\min}I$ coupled with discrete neighborhood quantization $\delta_a(W) = \min_{\emptyset \neq A \subseteq N(0) \text{ IS}} |V_A - a|$.
     - **Exact closed-form corollary for ALL odd cycles $C_n$ ($n \ge 5$):**
       $$\alpha(C_n) \;\le\; \frac{n}{4 - 2\cos(\pi/n)} \;<\; \frac{n\cos(\pi/n)}{1+\cos(\pi/n)} = \vartheta(C_n)$$
       (`C_5: 2.09911`, `C_7: 3.18462`, `C_9: 4.24405`, `C_{11}: 5.28588`, `C_{19}: 9.37218`, `C_{25}: 12.40220`).
     - Beats Lovász $\vartheta$ on **`C_7^c`** (`2.06147 < 2.10992` with genuinely non-PSD `lmin = -0.132`), **`C_7^2`** (`10.9453 < 11.0069`), **`C_{19}^2`** (`88.7668 < 89.0149`), **`C_{25}^2`** (`154.7664 < 155.0155`), exact `5.0000` on `C_5^2`.
     - Universal $k$-regular integer-degree spectral bound $\alpha(G) \le \min_{m \ge 1} \frac{m(m+1)n}{m(m+1) + (2m+1)k + k\lambda_{\min}}$ beats unweighted Hoffman on `W_196` (`60.149 < 60.322` at $m=6$).
   - **Hypercontractive Single-Graph Bound $\Phi_{1.5 \to 3.0}(G)$:** Strictly beats Lovász $\vartheta$ on single graphs (`C_5: 2.0923`, `C_7: 3.1557`, `C_7^c: 2.0326`), with explicit counterexample proving why naive $M = J + cA$ breaks $\boxtimes$-submultiplicativity (`Phi(C_5)^2 = 4.378 < 5`, `min((M^{\otimes 2})|_{I_5}) = -0.3537 != 1`, because mixed edge/non-edge pairs pick up `c < 0`).

---

## 2. Detailed Experimental & Theoretical Tables

### 2.1 Exact Hierarchy Comparison on $C_7^{\boxtimes d}$ ($d = 1..4$) & $(C_7^c)^{\boxtimes d}$ ($d = 1..4$)

| Relaxation / Bound | $d = 1$ | $d = 2$ | $d = 3$ | $d = 4$ | Notes |
|---|---|---|---|---|---|
| Exact / Record $\alpha(C_7^d)$ | `3` | `10` | `33` | `108` (`<= 112/114`) | Primal ground truth |
| Lovász $\vartheta(C_7)^d$ (`= Schrijver + CLQ + MET + SUB`, $d \ge 4$) | `3.317667` | `11.006916` | `36.517283` | `121.152193` | Cycle 1 collapse |
| `1 + theta(C_7^d \ N[0])` (all $B_d$-irreps, no $S_3$, no nn) | `3.000000` | `10.747682` | `36.473453` | **`121.1522`** | **Collapses at $d = 4$!** |
| `1 + theta'(C_7^d \ N[0])` (all $B_d$-irreps, $X \ge 0$) | `3.000000` | `10.633271` | `36.347977` | `>= 118.0650` | `Thm D1-KCOND` LB |
| `2 + max_u theta(C_7^d \ (N[0] u N[u]))` | — | `10.476126` | `36.282338` | `>= 116.3402` | Certified dual $\lambda_{\max}$ |
| `2 + max_u theta'(C_7^d \ (N[0] u N[u]))` | — | `10.406051` | `36.077424` | `>= 116.3402` | `>= 114.9778` ALL $u$ |
| **`Las_{1.5}(C_7^d)` (no `P_3 >= 0`, all $B_d$-irreps + $S_3$)** | `3.000000` | `10.301424` | `35.243830` | **`119.939509`** | Gap `1.2127` at $d=4$! |
| **`Las_{1.5}(C_7^d)` (`P_3 >= 0`, all $B_d$-irreps + $S_3$)** | `3.000000` | `10.260455` | `35.127507` | **`119.536709`** | Dual UB `<= 119.5367091`! |
| `Las_{1.5} + 2^d`-Cliques (`+ SA_3` at $d=3$) | `3.000000` | `10.260455` | `35.127507` | **`119.536709`** | Identical to `Las_{1.5}`! |
| `Las_{1.5}(C_7^d)^{1/d}` (per-dim root) | `3.000000` | `3.203195` | `3.275034` | **`3.306544`** | Drifting $\to 3.317667$ |
| **Fourier Dual:** `1 + theta((C_7^c)^d \ N[0])` vs $\vartheta(C_7^c)^d$ | `2.0000 / 2.1099` | `4.2674 / 4.4517` | `9.2960 / 9.3928` | **`19.81805 / 19.81805`** | **Collapses at $d = 4$!** |

### 2.2 `Las_{1.5}(C_7^4)` Dual $B_4$-Irrep Attribution & `q_4` Infeasibility Margins

- **Fixed-`q_4` max-margin test (`wd_c2_las15_full_b4.json`):**
  - With `P_3 >= 0`: `status = optimal`, `s* = -0.00324498 < 0` (**infeasible**).
  - Without `P_3 >= 0`: `status = optimal`, `s* = -0.00280291 < 0` (**infeasible**).
- **Top active $B_4$-irrep dual blocks in `Las_{1.5}(C_7^4) <= 119.53670909` (`wd_c2_las15_c74_clq_and_dual.json`):**
  - `k=1:(3)xtriv` (`mult=4, dim=56`): `tr(Z) = 529.17`, `lmax = 359.38`
  - `k=0:(3,1)xtriv` (`mult=3, dim=42`): `tr(Z) = 447.85`, `lmax = 321.61`
  - `k=1:(2,1)xtriv` (`mult=8, dim=58`): `tr(Z) = 353.66`, `lmax = 189.03`
  - `k=2:(2)x(2)` (`mult=6, dim=57`): `tr(Z) = 230.76`, `lmax = 126.32`
  - `k=0:(4)xtriv` [trivial irrep] (`mult=1, dim=30`): `tr(Z) = 203.98`, `lmax = 147.83` (`10.3%` of total trace)
  - `k=2:(2)x(1,1)` (`126.12`), `k=2:(1,1)x(2)` (`49.52`), `k=3:trivx(3)` (`41.32`).

### 2.3 Spatial $V_S(x)$ Conservation Law & Phase-Coherent Bispectrum (`d = 1..6`)

| Witness | $d$ | $M$ | $M/\vartheta^d$ | $E_{\mathrm{spatial}}$ (`%` def.) | $E_{\mathrm{spectral}}$ (`%` def.) | $\min\|1-V_S\|$ | $C_{33}/(\vartheta/7)^d$ | $I_{33}/\text{flat}$ | $C_{33}/I_{33}$ | $\text{bisp}_{33}/\mathcal{L}_d$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `d1_M3` | 1 | 3 | `0.90425` | `0.06004` (`62.7%`) | `0.03571` (`37.3%`) | `0.1099` | `0.20x` | `1.00x` | `1.00x` | `0.674` |
| `d2_M10` | 2 | 10 | `0.90852` | `0.04456` (`48.7%`) | `0.04692` (`51.3%`) | `0.0761` | `0.42x` | `0.73x` | `0.94x` | `0.813` |
| `d3_M33` | 3 | 33 | `0.90368` | `0.03154` (`32.7%`) | `0.06478` (`67.3%`) | `0.0339` | `0.77x` | `0.78x` | `1.25x` | `0.838` |
| `d4_func_108` | 4 | 108 | `0.89144` | `0.02998` (`27.6%`) | `0.07858` (`72.4%`) | `0.0084` | `1.84x` | `0.82x` | `2.65x` | `0.854` |
| `d5_func_367` | 5 | 367 | `0.91307` | `0.01689` (`19.4%`) | `0.07005` (`80.6%`) | `0.0021` | `3.12x` | `0.88x` | `4.01x` | `0.876` |
| `d5_L343_code` | 5 | 343 | `0.85336` | `0.02562` (`17.5%`) | `0.12102` (`82.5%`) | `0.0318` | `4.10x` | `0.14x` | `37.00x` | `0.755` |
| `d5_H11223_315` | 5 | 315 | `0.78369` | `0.08137` (`37.6%`) | `0.13494` (`62.4%`) | `0.0026` | `9.12x` | `0.74x` | `13.70x` | `0.882` |
| `d6_func_1109` | 6 | 1109 | `0.83164` | `0.04825` (`28.7%`) | `0.12011` (`71.3%`) | `0.0005` | `15.03x` | `0.97x` | `16.73x` | `0.912` |
| `d6_notrip_1106` | 6 | 1106 | `0.82939` | `0.05197` (`30.5%`) | `0.11865` (`69.5%`) | `0.0005` | `16.34x` | `0.97x` | `17.73x` | `0.943` |
| `d6_func_np_1098` | 6 | 1098 | `0.82339` | `0.05227` (`29.6%`) | `0.12434` (`70.4%`) | `0.0005` | `16.58x` | `0.97x` | `18.24x` | `0.931` |

### 2.4 D2 Non-Conic / Non-Rank Diagnostic Gauntlet

| Graph | $\alpha(G)$ | $\vartheta(G)$ | `Thm D2-NONPSD-QV` | `Phi_{1.5->3.0}` | `Las_{1.5}` | `W32.3` / $\boxtimes$-Status |
|---|---:|---:|---:|---:|---:|---|
| `C_5` | 2 | `2.23607` | **`2.09911`** | **`2.09233`** | `2.00000` | All `< sqrt(5)` $\implies$ non-$\boxtimes$-submult. |
| `C_7` | 3 | `3.31767` | **`3.18462`** | **`3.15568`** | `3.00000` | Closed form `7/(4-2 cos pi/7)` |
| `C_7^c` | 2 | `2.10992` | **`2.06147`** (`lmin=-0.132`) | **`2.03261`** | `2.00000` | All `< 2.10992` (violate `W32.3`) |
| `C_9, C_19, C_25` | 4, 9, 12 | `4.360, 9.435, 12.451` | **`4.244, 9.372, 12.402`** | — | — | Beats $\vartheta(C_n)$ for all odd $n \ge 5$ |
| `C_5^2` | 5 | `5.0000` | **`5.0000`** | *(tensor fails: `4.378 < 5`)* | `5.00000` | Exact tight check |
| `C_7^2` | 10 | `11.0069` | **`10.9453`** | — | `10.26045` | `2-vtx th' <= 10.4061` |
| `C_19^2, C_25^2` | 85, 150 | `89.015, 155.016` | **`88.767, 154.766`** | — | — | Drops `0.248, 0.249` |
| `W_196` | 32 | `36.502` ($\vartheta'_{\mathrm{clq}}=35.327$) | `60.149` *(unwtd < Hoff `60.32`)* | — | *(1-vtx `35.807`)* | **`2-vtx th' <= 35.430335`** (`226/226` orbits) |

---

## 3. Clean Pure-Kernel Lean 4 Proof Targets for `@formal-verifier-22` (`Stage22C2.lean`)

1. **`thm_D1_KCOND_vertex_transitive_lb` (4 lines, elementary linear algebra):**
   - *Statement:* If $Y \in \mathbb{R}^{n \times n}$ is symmetric PSD with $Y \ge 0$, $Y_{ii} = 1/n$, $Y \mathbf{1} = \frac{\tau}{n}\mathbf{1}$, and $U \subseteq [n]$ has $|U| = m > 0$, then:
     1. $v^\top Y v \ge \frac{\tau}{n^2}(\mathbf{1}^\top v)^2$ for all $v \in \mathbb{R}^n$ (decompose $v = \frac{\mathbf{1}^\top v}{n}\mathbf{1} + w$ with $w \perp \mathbf{1}$, use $Y\mathbf{1} \perp w$ and $w^\top Y w \ge 0$).
     2. Taking $v = \mathbf{1}_U$ and $Z = \frac{n}{m} Y_{UU}$ gives $Z \succeq 0$, $Z \ge 0$, $\mathrm{Tr}(Z) = 1$, and $\langle J_U, Z \rangle \ge \frac{m}{n}\tau$.
     3. *Corollaries:* For $G = C_7^{\boxtimes d}$ and any $k$-IS $I$ with $k \cdot 3^d < 7^d$, $k + \vartheta'(C_7^{\boxtimes d} \setminus N[I]) \ge k + (1 - k(3/7)^d)\vartheta(C_7)^d$; at $d = 4, k = 2$, $2 + \frac{2239}{2401}\vartheta(C_7)^4 > 114.97 > 112$.
2. **`thm_D1_3PT_DUAL_complement_support` (Fourier / PSD complementary slackness):**
   - *Statement:* If $W \succeq 0$ and $M - q q^\top \succeq 0$ satisfy $\langle W, M - q q^\top \rangle = 0$, then $W(M - q q^\top) = 0$. Applied to $W^{(d)} = W_1^{\otimes d}$ and any $S_3$-symmetric 3-point PSD matrix $M^{(0)}$ achieving $\sum q = \vartheta(C_7)^d$, this forces $\widehat{M^{(0)}}(a, b) = 0$ on $a, b,$ or $a - b \in B_d \setminus \{0\}$ and $\widehat{M^{(0)}}(a, a) = \widehat{M^{(0)}}(0, a) = \vartheta^d \widehat{q}(a)$, producing a feasible primal Lovász matrix for $(C_7^c)^{\boxtimes d} \setminus N[0]$ of objective $\vartheta(C_7^c)^d - 1$.
3. **`thm_D2_NONPSD_QV_general` & `thm_D2_odd_cycle_closed_form` (5 lines, zero SDP):**
   - *Statement:* Let $G$ be a $k$-regular graph on $n$ vertices with adjacency eigenvalues $\lambda_i \in [\lambda_{\min}, k]$, and let $S$ be any maximal independent set of size $M$. Since every $x \notin S$ has $d_S(x) = |N(x) \cap S| \in \mathbb{Z}_{\ge 1}$, for EVERY integer $m \ge 1$ we have $(d_S(x) - m)(d_S(x) - (m+1)) \ge 0$, while $A^2 \preceq (k + \lambda_{\min}) A - k\lambda_{\min} I$ gives $\sum_{x \notin S} d_S(x)^2 = \mathbf{1}_S^\top A^2 \mathbf{1}_S \le (-k \lambda_{\min}) M$, yielding:
     $$M \cdot \left(m(m+1) + (2m+1)k + k\lambda_{\min}\right) \;\le\; m(m+1)\, n.$$
   - *Odd-cycle closed-form corollary ($m = 1, k = 2, \lambda_{\min} = -2\cos(\pi/n)$):* For every odd $n \ge 5$,
     $$\alpha(C_n) \;\le\; \frac{n}{4 - 2\cos(\pi/n)} \;<\; \frac{n\cos(\pi/n)}{1 + \cos(\pi/n)} = \vartheta(C_n)$$
     (since $(2c - 1)(c - 1) < 0$ for all $c \in (1/2, 1)$).

---

## 4. Deliverables & Hygiene Verification

All scripts, JSON outputs, and independent verifier live strictly under `research/02_discovery_stages/stage22/cycle2/wedge_d/` plus this report (`research/02_discovery_stages/stage22/cycle2/wedge_d_c2.md`):
- `wd_c2_b4_theta_cond.py` $\to$ `wd_c2_b4_theta_cond.json`
- `wd_c2_las15_full_b4.py` $\to$ `wd_c2_las15_full_b4.json`
- `wd_c2_las15_c74_clq_and_dual.py` $\to$ `wd_c2_las15_c74_clq_and_dual.json`
- `wd_c2_w196_and_2vtx_cond.py` $\to$ `wd_c2_w196_and_2vtx_cond.json`
- `wd_c2_bispectrum_and_vs_quant.py` $\to$ `wd_c2_bispectrum_and_vs_quant.json`
- `wd_c2_d2_nonconic_gauntlet.py` $\to$ `wd_c2_d2_nonconic_gauntlet.json`
- `wd_c2_verify_all.py` $\to$ `wd_c2_verify_all_out.json` (`6/6 PASS, 0 FAIL`)

Zero edits to `cycle1/`, `Stage22C1.lean`, `ShannonC7/`, or any read-only paths; zero `/tmp` writes; zero `.pyc`, `__pycache__`, binaries, or `.tmp_work*` directories.
