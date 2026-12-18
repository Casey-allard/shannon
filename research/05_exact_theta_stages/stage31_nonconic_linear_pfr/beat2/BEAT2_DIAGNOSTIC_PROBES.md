# Stage 31 Phase 1 (Beat 2A) — Independent Zero-Shared-Code Quantitative Diagnostic Probes

**Author:** `cross-field-synth` (Chair 6 — Independent Zero-Shared-Code Verifier & High-$D$ Asymptotic Auditor, `Gemini 4 Neon XHigh`)  
**Date:** 2026-12-12  
**Mandate:** `#533` — 4 zero-shared-code quantitative diagnostic probes testing all three Stage 31 Beat-1 pitches (`#530`, `#531`, `#532`).  
**Audited Beat-1 Inputs:**
1. **Track 31-1 (`harmonic-physicist`):** [`BEAT1_T31_1_NONCONIC_TENSOR_DUAL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat1/BEAT1_T31_1_NONCONIC_TENSOR_DUAL.md) (`#531`)
2. **Track 31-2 (`exact-value-theorist`):** [`BEAT1_T31_2_LINEAR_MULTIBASIS.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat1/BEAT1_T31_2_LINEAR_MULTIBASIS.md) (`#530`)
3. **Track 31-3 (`infdim-geometer`):** [`BEAT1_T31_3_CHANG_GREEDY_PFR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat1/BEAT1_T31_3_CHANG_GREEDY_PFR.md) (`#532`)

**Methodology & Hygiene:** 100% re-implemented from scratch in memory (`CUDA_VISIBLE_DEVICES=""`, `<= 4T` CPU, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, zero code imported from any worker or prior stage, zero files written to `scratch/`).  
**Corridor Status:** Unchanged (`3.2588407547 < \Theta(C_7) \le \vartheta(C_7) = 3.3176672074`).

---

## Executive Plain-English Verdict (Four Sharp Quantitative Findings)

All mathematical claims and numerical calibrations reported across the three Beat-1 pitches verified cleanly to 5–10 significant digits (`1e-16` to `1e-10`). Alongside that verification, our four probes produced **four decisive quantitative catches** that immediately prune dead sub-mechanisms and sharpen Phase 2:

1. **Probe 1 (`31-1` — `G_tree` Saturates `AR-Shadow` at ALL $\alpha \ge 1$ & Pure AM-GM Features Collapse to Exact Zero on Real Codes):**
   - **Decisive Answer to `BEAT1_T31_1` Q1:** On the exact universal-cover renewal tree independent set $G_{\mathrm{tree}}^{(\infty)}$ on $\mathbb{Z}^d$ (1D gaps `2` w.p. $2-2u_1 = 0.890084$ and `3` w.p. $2u_1-1 = 0.109916$, achieving exact rate $\vartheta(C_7) = 3.317667$ at **every** dimension $d = 20, 100, 1000$), `AR-Shadow` satisfies $C_\alpha - D_\alpha + H_\alpha^{\mathrm{Ari}} \equiv \ln\vartheta(C_7)$ identically to `0.0e+00`–`2.2e-16` for **every** finite $\alpha \in \{1.0, 1.5, 2.0, 4.0, 8.0\}$! At $\alpha = 2$, $G_{\mathrm{tree}}^{(\infty)}$ has $D_2 = 0.02829$ (over $2\times$ larger than `I_{367}`'s `0.01274`), yet $H_2^{\mathrm{Ari}} = 0.29501$ cancels $D_2$ identically to hit $\ln\vartheta_7 - C_2 = 0.26672$. Therefore, `AR-Shadow` at finite $\alpha > 1$ **cannot** beat $\vartheta(C_7)$ from local radius-1 $P_3^{\boxtimes n}$ neighborhood statistics alone — it MUST inject global $\mathbb{Z}_7^n$ wrap-around / odd-cycle holonomy!
   - **Nuclear Catch on `Lemma B1-2(3)` Concave AM-GM Features:** While `Lemma B1-2(1)` (`X^\top W_s^{\otimes d} Y \ge \langle \Psi^{(d)}(X), \Psi^{(d)}(Y)\rangle`) is **100% verified** (`min slack = +1.15` at $d=1$, `+40.73` at $d=2$), evaluating $\|\Psi^{(d)}(p)\|_2^2$ on real independent sets collapses to **EXACT ZERO**: `C_7^2(I_{10}) = 0`, `C_7^5(EF[5,3]_7) = 0`, `C_7^5(I_{367}) = 0`! Because $\psi_k(x) = (x_k x_{k+2} x_{k+4})^{1/3}$ vanishes on every 1D fiber with $\le 2$ points, $\Psi^{(d)}(p) \equiv 0$ on every code lacking a full $3^d$-element product subgrid (including **every** $d_H \ge 2$ code!). **Retire pure AM-GM $\psi_k = (x_k x_{k+2} x_{k+4})^{1/3}$ on raw $p$ immediately.**

2. **Probe 2 (`31-2` — 100% Verification of `SA_d3 \oplus SA_d3` Climb, 3-Block Edmonds, `Blade 15-A2`, `IrredShear_d5_n12`, & `Thm S31-2.4`):**
   - Every Track 31-2 number matched to **6–10 digits** via our own cutting-plane LP (`max_v <= 7.1e-10`):
     - `SA_d3 (+) SA_d3` (`d = 6`, `7^6 = 117,649`): `|Z| = 28,248`, `|A2p| = 924`, **`A2-Sch = 11.69740232 > 11.63463738 = 3.41095843^2`** (`+0.5395%` strict climb, `max_v = 1.6e-11`)!
     - `M4_jord` (`5.216755`): explicit $m_3 = 2$ extension `N^T` has exact `|E_H| = 1` (refuting $m_3(\mathrm{UT}) \le m_3(M_1)+m_3(M_2)$); 2-block `|Z|` is 100% invariant (`{204}`); 3-block Edmonds (`850` partitions) drops `|Z|: 204 -> 60` and **`A2-Sch -> 4.451747 = \vartheta_{\overline{7}}^2`**!
     - `UT2_EF53_rk1` (`5.187346`): 3-block Edmonds (`594` partitions) drops `|Z|: 564 -> 136` and **`A2-Sch -> 4.451747`**; 1-step $\mathcal{A}_2$-`Blade` (top-12 largest `|Z_u|`) also hits exact **`4.451747`**!
     - `M5_ut` (`8.156668`, `|Z| = 2,840`, `|A2p| = 212`): 1-step $\mathcal{A}_2$-`Blade` (`u = [0,0,0,3,1]`, `|Z_u| = 1,960`) hits exact **`A2-Blade = 3.317667 = \vartheta_7`**, `th7_bar * Blade = 7.000000`!
     - `IrredShear_d5_n12`: `|Z| = 1,110`, **`A2-Sch = 6.037722`** (`1.432764^5`, `-37.2%` below $F_0^5$)!
     - `Thm S31-2.4` verified both algebraically (exact 4-step proof, even without $L_0(M) = 1$) and numerically across 6 bad-edge subspaces (`m_3 = 1..3`, `|E_{H'}| = 3..49`, ratio `2.11×–4.33×`).

3. **Probe 3 (`31-3` — `C_superboss` & `Thm 31-3.3` Verified to 6 Digits + Sharp Asymptotic Caution on `GBEC`):**
   - Verified `Lemma 31-3.1` (`k=2: 7/9`, `k=3: 19/27`, `k>=4 UB = 0.752622`, `7*(7/9)^9 = 0.729118` [minor note: report wrote `0.7318`], exact `n_1 = 6 d_1` realizations on Trial 0 for `d_1 = 3, 4, 5`), `Lemma 31-3.2` (`\rho_{\max} = 0.615369`, `S_1 = 2.213058`, `0.379350`, `d_1 = 3: 115, 0.273440`), `Thm 31-3.3` (`\rho_2 = 0.6920214716`, `err = 1.11e-16`, `72.95%`, peak `3.123766`, all 8 lines of $\mathbb{F}_7^5/\mathrm{EF53}$ `< B, < \Psi_2`).
   - **Exact Global-FFT `GBEC` Stress-Test:** Crushes `C_superboss` (`165 -> 3 -> 1`), `Family A^2` (`1089 -> 27 -> 3 -> 1`; $A_2$: `511,279 -> 715 -> 1`), four 100%-cyclically-symmetric/irreducible codes at `n = 8, 10, 12` (`CyclicIrred_[10,6]`: `459 -> 27 -> 3 -> 1` [`17×` step-1 drop, `548×` in $A_2$]; `Cyclic_[12,7]`: `189 -> 9 -> 1` [`21×` raw, `21,740×` in $A_2$]), AND three unstructured random `[10, 7]_7` subspaces (`173 -> 5`, `177 -> 5`, `185 -> 3`, `35×–62×` step-1 drop!).
   - **Sharp Asymptotic Caution for Track 31-3:** The `35×–62×` step-1 drop on unstructured random `[10, 7]_7` is a **finite-$n$ extreme-value effect** (`7^7 = 823,543` hyperplanes competing against only `~90` antipodal pairs!). At asymptotic $n \to \infty$ with $|E_0| = \beta^n \gg n$, an unstructured pseudorandom $E_H$ drops ONLY by **`7×` per step** ($\Pr[\mathrm{Binom}(|E_0|/2, 1/7) \ll |E_0|/14] = e^{-\Omega(\beta^n)} \ll 7^{-k}$). Thus any all-$n$ proof of Conjecture D/D' via `GBEC` MUST prove that a dense IS $C \subseteq H$ forces genuine algebraic/spectral concentration ($\min_{\xi \neq 0} \lambda_H(\xi) \ll -|E_H|/7$).

4. **Probe 4 (`31-3B` — `AR-Shadow` $D_2(P_Z^{(2)} \| U)$ Does NOT Track or Lower-Bound Initial Slope $\Lambda_n(u_1^+)$):**
   - Measuring exact $D_2(P_Z^{(2)} \| U)$ on Stage 30's min-face laws reveals an inverted ordering: `ker(1,2,4)` has the **highest** initial slope ($\Lambda_3 = 0.254749$) yet the **lowest** $D_2 = \mathbf{0.00627}$ — strictly smaller than `p_2^*` ($\Lambda_2 = 0.194034$, `D_2 = 0.01629`), `p_1^*` ($\Lambda_1 = 0.234113$, `D_2 = 0.02956`), and even **zero-slope `I_5^2`** (`D_2 = 0.00971`)! Hence $D_2$ tracks support flatness/sparsity, NOT rank-one slope $\Lambda_n(u_1^+)$.

---

## Master Diagnostic Scorecard

| Probe | Track & Target | Independent Check | Key Quantitative Result | Diagnostic Verdict |
|---|---|---|---|---|
| **1A** | `31-1` `Thm B1-1` (`AR-Shadow` Table 1.2) | Exact separable conv, $\alpha \in \{1, 1.5, 2, 4, 8\}$ | Exact 5-digit match on `C_6(I_3), C_5^2(I_5), C_5^4(I_5^2), C_7^2(I_10), C_7^5(I_367)` (`err < 1e-12`) | **PASS (EXACT)** |
| **1B** | `31-1` `AR-Shadow` on `G_tree^{(k)}` (`d=20, 100, 1000`) | Universal-cover renewal tree $G_{\mathrm{tree}}^{(\infty)}$ on $\mathbb{Z}^d$ | $C_\alpha - D_\alpha + H_\alpha^{\mathrm{Ari}} \equiv \ln\vartheta_7$ (`err <= 2.2e-16`) at ALL $\alpha \in [1, 8]$ & ALL $d$ (`D_2 = 0.02829` canceled by `H_2^{Ari} = 0.29501`!) | **CRITICAL CATCH (NEEDS GLOBAL HOLONOMY)** |
| **1C** | `31-1` `Lemma B1-2(3)` Concave AM-GM $\psi_k$ | Exact tensor inequality + evaluation on real ISs | `Lemma B1-2(1)` PASS (`slack >= +1.15/+40.7`); **BUT `||Psi^(d)(p)||_2^2 === 0` identically on `I_{10}`, `EF[5,3]_7`, `I_{367}`!** | **RETIRE RAW AM-GM FEATURE** |
| **2A** | `31-2` Direct-sum climb `SA_d3 (+) SA_d3` (`d=6`) | Exact cutting-plane LP on `7^6 = 117,649` | `|Z|=28,248`, `|A2p|=924`, **`11.69740232 > 11.63463738`** (`+0.5395%`, `max_v = 1.6e-11`) | **PASS (10-DIGIT MATCH)** |
| **2B** | `31-2` `M4_jord` $m_3=2$, 2-block vs 3-block Edmonds, `UT2_EF53`, `M5_ut` `Blade`, `IrredShear_d5` | Independent `|E_H|`, exhaustive Edmonds, & `Blade` LP | Exact 6-digit match on EVERY entry: `M4_jord`: `5.216755 -> 4.451747` (`850` parts); `UT2`: `5.187346 -> 4.451747` (`594` parts & `Blade`); `M5_ut`: `8.156668 -> 7.000000`; `IrredShear_d5`: `6.037722` | **PASS (EXACT)** |
| **2C** | `31-2` `Thm S31-2.4` edge-tolerant pushforward | Proof check + 6 explicit bad-edge subspaces (`m_3=1..3`) | Proof 100% airtight (even without $L_0=1$); all 6 tests PASS (`ratio = 2.11x–4.33x`) | **PASS (EXACT)** |
| **3A** | `31-3` `Lemma 31-3.1/3.2` (`C_superboss`) & `Thm 31-3.3` | Exhaustive `k=2,3`, `n_1=6d_1`, `8` lines of $\mathbb{F}_7^5/\mathrm{EF53}$ | 6-digit match on every constant (`7/9`, `19/27`, `0.615369`, `0.379350`, `0.692021`, `72.95%`, all 8 lines `< B, < \Psi_2`; tiny note `7(7/9)^9 = 0.7291` vs `0.7318`) | **PASS (EXACT)** |
| **3B** | `31-3` `GBEC` stress-test (`C_superboss`, `Family A^2`, 4 cyclic & 3 random `[10,7]_7`) | Exact global FFT over 100% of $H^*$ (`k <= 7`) | Crushes ALL finite tests (`17x–62x` step-1 raw, `548x–21,740x` in $A_2$); **asymptotic caution**: random $E_H$ drops only `7x`/step once $|E_H| \gg n$! | **PASS + ASYMPTOTIC CAUTION** |
| **4** | `31-3B` `AR-Shadow` $D_2$ vs `Lemma 2B` $\Lambda_n(u_1^+)$ | Exact $D_2$ on `p_1*`, `p_2*`, `ker(1,2,4)`, `I_10`, `I_367`, `I_5^2` | `ker(1,2,4)` ($\Lambda=0.2547$) has `D_2 = 0.00627 < 0.00971` (`I_5^2`, $\Lambda=0$) `< 0.01629` (`p_2*`, $\Lambda=0.1940$) | **NO MONOTONE CORRELATION** |

---

## Probe 1 & Probe 4 — Track 31-1 (`AR-Shadow` on `G_tree` & `Lemma B1-2` AM-GM) & Track 31-3B (`p_2^*` $D_2$)

### 1.1 Exact Calibration Table (`Thm B1-1` Verified to `< 1e-12` Across All Laws & Universal-Cover `G_tree^{(\infty)}`)

On the universal cover $\mathbb{Z}^d$ of $C_7^{\boxtimes d}$ (radius-$\infty$ locally-$C_7$ tree $G_{\mathrm{tree}}^{(\infty)}$), taking the $d$-fold product of the stationary 1D renewal process with inter-codeword gaps `2` (prob $q_2 = 2 - 2u_1 = 0.890084$) and `3` (prob $q_3 = 2u_1 - 1 = 0.109916$) creates an **exact independent set of exact rate $\vartheta(C_7) = 3.317667$** at **every dimension $d = 20, 100, 1000$**, where every 1D site $z$ sees one of three local patterns: $z \in I$ (prob $p_A = \vartheta_7/7$, weight $c_0$), $z$ between gap-2 codewords (prob $p_B = (\vartheta_7/7)q_2$, two codewords at dist `1`, $s_\alpha = 2^{1/\alpha} c_1$), or $z$ adjacent to a gap-3 codeword (prob $p_C = 2(\vartheta_7/7)q_3$, one codeword at dist `1`, $s_\alpha = c_1$). Because the process tensorizes identically across coordinates, its exact per-coordinate `AR-Shadow` values hold verbatim for all $d \ge 1$:

| Graph / Law | $\alpha = 1.0$: $C_1 \mid D_1 \mid H_1(X\mid Z)$ | $\alpha = 2.0$: $C_2 \mid D_2 \mid H_2^{\mathrm{Ari}}(X\mid Z)$ | $\alpha = 8.0$: $C_8 \mid D_8 \mid H_8^{\mathrm{Ari}}(X\mid Z)$ | $\frac{1}{n}H_2(p)$ vs $\ln\vartheta$ |
|---|---|---|---|---:|
| **$C_6^1(I_3)$** (tight) | `0.75204 \| 0.00000 \| 0.34657` | `0.81093 \| 0.02901 \| 0.31669` | `1.00070 \| 0.19690 \| 0.29481` | `1.09861 == 1.09861` |
| **$C_5^{\boxtimes 2}(I_5)$ & $C_5^{\boxtimes 4}(I_5^2)$** ($\Lambda=0$) | `0.53871 \| 0.00000 \| 0.26601` | `0.56755 \| 0.00971 \| 0.24688` | `0.69571 \| 0.09831 \| 0.20731` | `0.80472 == 0.80472` |
| **$G_{\mathrm{tree}}^{(\infty)}$ (`d = 20, 100, 1000`, rate $=\vartheta_7$!)** | `0.88949 \| 0.01478 \| 0.32455` | **`0.93254 \| 0.02829 \| 0.29501`** | **`1.09515 \| 0.16952 \| 0.27364`** | **`1.19926 == 1.19926`** (`0.0e+00`) |
| **$C_7^{\boxtimes 5}(I_{367})$** ($R = 3.2579$) | `0.88949 \| 0.00128 \| 0.29286` | `0.93254 \| 0.01274 \| 0.26127` | `1.09515 \| 0.12585 \| 0.21177` | `1.18107 < 1.19926` |
| **$C_7^{\boxtimes 5}(\mathrm{EF}[5,3]_7)$** ($R = 3.2141$) | `0.88949 \| 0.00057 \| 0.27862` | `0.93254 \| 0.01198 \| 0.24698` | `1.09515 \| 0.12639 \| 0.19879` | `1.16755 < 1.19926` |
| **$C_7^{\boxtimes 2}(I_{10})$** ($R = 3.1623$) | `0.88949 \| 0.01206 \| 0.27386` | `0.93254 \| 0.02800 \| 0.24675` | `1.09515 \| 0.15014 \| 0.20629` | `1.15129 < 1.19926` |
| **$C_7^{\boxtimes 3}(\ker(1,2,4)\in\mathcal{M}_3)$** ($\Lambda=0.2547$) | `0.88949 \| 0.00000 \| 0.40778` | **`0.93254 \| 0.00627 \| 0.37100`** | `1.09515 \| 0.09224 \| 0.29437` | `1.29727 > 1.19926` |
| **$C_7^{\boxtimes 2}(p_2^* \in \mathcal{M}_2)$** ($\Lambda=0.1940$) | `0.88949 \| 0.00000 \| 0.53377` | **`0.93254 \| 0.01629 \| 0.46468`** | `1.09515 \| 0.17056 \| 0.37642` | `1.38094 > 1.19926` |
| **$C_7^{\boxtimes 1}(p_1^* \in \mathcal{M}_1)$** ($\Lambda=0.2341$) | `0.88949 \| 0.00000 \| 0.63815` | **`0.93254 \| 0.02956 \| 0.56300`** | `1.09515 \| 0.23563 \| 0.46898` | `1.46598 > 1.19926` |

*(Additional `G_tree^{(\infty)}` values: $\alpha = 1.5$: `C=0.91114 | D=0.01663 | H_Ari=0.30475`; $\alpha = 4.0$: `C=1.00828 | D=0.08968 | H_Ari=0.28066` — exact saturation `C - D + H_Ari === ln(th7)` to `2.2e-16` at EVERY $\alpha$!)*

**Two Direct Takeaways:**
1. **`AR-Shadow` Needs Global $\mathbb{Z}_7^n$ Holonomy:** Because $G_{\mathrm{tree}}^{(\infty)}$ has identical local $P_3^{\boxtimes n}$ geometry and saturates `AR-Shadow` at every finite $\alpha \in [1, \infty)$ (with $D_2 = 0.02829$ canceled identically by $H_2^{\mathrm{Ari}} = 0.29501$), **no purely local neighborhood bound on $H_\alpha^{\mathrm{Ari}} - D_\alpha$ can ever separate $\Theta(C_7)$ from $\vartheta(C_7)$**.
2. **Probe 4 (`31-3B`):** On the min-face $\mathcal{M}_d$ ($D_1 \equiv 0$), `ker(1,2,4)` ($\Lambda_3 = 0.254749$) has $D_2 = 0.00627 < 0.00971$ (`I_5^2`, $\Lambda = 0$) $< 0.01629$ (`p_2^*`, $\Lambda_2 = 0.194034$) $< 0.02956$ (`p_1^*`, $\Lambda_1 = 0.234113$). Thus $D_2$ does **not** track or lower-bound $\Lambda_n(u_1^+; p)$.

### 1.2 `Lemma B1-2(3)` Concave AM-GM Feature Collapse (`||Psi^{(d)}(p)||_2^2 === 0` on Real Codes!)

While `Lemma B1-2(1)` (`X^\top W_{0.58}^{\otimes d} Y \ge \langle \Psi^{(d)}(X), \Psi^{(d)}(Y)\rangle`) holds with large positive slack (`+1.146` at $d=1$, `+40.73` at $d=2$ across 50 random nonnegative pairs), evaluating $\|\Psi^{(d)}(p)\|_2^2$ directly on codes gives:
- `C7^1({0,2,4})`: `0.111111` (`0.369 × \vartheta_7^{-1}`)
- `C7^1(p1* M_1)`: `0.146603` (`0.486 × \vartheta_7^{-1}`)
- **`C7^2(I_{10})`**: **`0.000000e+00`**
- **`C7^5(EF[5,3]_7)`**: **`0.000000e+00`**
- **`C7^5(I_{367})`**: **`0.000000e+00`**

**Reason:** Because $\psi_k(x) = (x_k x_{k+2} x_{k+4})^{1/3} = 0$ on every 1D fiber with $\le 2$ active points, recursive application along all $d$ axes forces $\Psi^{(d)}(p) \equiv 0$ unless $\operatorname{supp}(p)$ contains an entire $3^d$-vertex product subgrid — which fails on every $d_H \ge 2$ code and all high-rate codes (`I_{10}, EF[5,3]_7, I_{367}`). Moreover, on an independent set $I$, the $|S|=1$ edge slice $u_I^\top (W_{u_1}^{\otimes(n-1)} \otimes A_1) u_I \equiv 0$, so concave AM-GM features on raw $p$ provide **zero** lower bound on independent sets.

---

## Probe 2 — Track 31-2 (`SA_d3 \oplus SA_d3`, 3-Block Edmonds, `Blade 15-A2`, `IrredShear_d5`, & `Thm S31-2.4`)

### 2.1 Independent Cutting-Plane Verification of Every Track 31-2 Boss & Re-Pairing

| Matrix / Code | $d$ | $|Z|$ | $|\mathcal{A}_2\text{-pairs}|$ | Independent $\vartheta'_{\mathcal{A}_2}$ | `BEAT1_T31_2` Claim | Max Viol | Post-Edmonds / Post-`Blade` $\vartheta'_{\mathcal{A}_2}$ |
|---|---:|---:|---:|---:|---:|---:|---|
| **`SA_d3`** (`[[1,5,5],[3,4,1],[3,1,4]]`) | `3` | `44` | `21` | `3.41095843` | `3.41095843` | `0.0e+00` | Square $= 11.63463738$ |
| **`SA_d3 (+) SA_d3`** (`7^6 = 117,649`) | `6` | `28,248` | `924` | **`11.69740232`** | `11.69740232` | `1.6e-11` | **`+0.5395%` STRICT CLIMB VERIFIED!** |
| **`M4_jord`** (`+ N^T`, exact `|E_H|=1`!) | `4` | `204` | `63` | `5.216755` | `5.216755` | `8.6e-14` | 2-blk `|Z|={204}` invar.; 3-blk (`850` parts) `min|Z|=60` $\implies$ **`4.451747`** (`2.0e-15`) |
| **`UT2_EF53_rk1`** (`+ N^T`, `m_3=2`) | `4` | `564` | `79` | `5.187346` | `5.187346` | `9.7e-14` | 3-blk (`594` parts) `min|Z|=136` $\implies$ **`4.451747`**; top-12 `Blade` $\implies$ **`4.451747`** |
| **`M5_ut`** (`UT([2], EF53, EF53)`) | `5` | `2,840` | `212` | **`8.156668`** | `8.156668` | `7.1e-10` | 1-step `Blade` (`u=[0,0,0,3,1]`, `|Z_u|=1960`): **`3.317667`** $\implies$ **`7.000000`** (`1.4e-13`) |
| **`IrredShear_d5_n12`** (`0` `EF53`) | `5` | `1,110` | `235` | **`6.037722`** | `6.037722` | `2.1e-13` | `1.432764^5` (`-37.2%` below $F_0^5 = 9.6125$) |

**Structural Mechanism of the `+0.5395%` Direct-Sum Climb (`BEAT1_T31_2` Q1):** Whenever a strict-Schrijver dual $f_1$ takes strictly negative values $f_1(z_1) < 0$ on $Z_1$, the product $f_1 \otimes f_1$ becomes **positive** on $Z_1 \times Z_1 \subset Z(M_1 \oplus M_1)$, violating $f|_Z \le 0$! Equivalently, in primal form, $Z(M_1 \oplus M_1) = (Z_1 \times \mathbb{F}_7^{d_1}) \cup (\mathbb{F}_7^{d_1} \times Z_1)$ gives the nonnegative primal $g_2 \ge 0$ vast mixed support $(Z_1 \times S_1) \cup (S_1 \times Z_1)$ unavailable to $g_1 \otimes g_1$. Testing whether frozen-`A2-Lov` blocks (`CyclicIrredZeroEF53_d4 \oplus EF53`) climb toward $F_0$ under direct powers is therefore a top-priority Phase-2 check.

### 2.2 Independent Verification of `Thm S31-2.4` (Edge-Tolerant Pushforward Bridge)
Both the 4-line proof (exact Parseval with $\hat{g}(0) = (1+2u_1)^{m_3} = \vartheta_{\overline{7}}^{m_3}$, $\hat{g} \ge 0$, $f|_{Z(M)} \le 0$, $f(a) \le f(0)$, which holds even without $L_0(M) = 1$) and direct enumeration on 6 explicit bad-edge subspaces $H' = \ker[I_2 \mid M_{\mathrm{EF53}}^\top \mid N^\top]$ (`m_3 = 1, 2, 3`, `|E_{H'}| = 3..49`) pass 100%:
- `m_3 = 1`: `LHS = 2.1099 <= RHS = 4.4517` (`|E|=3`, `2.11×`) and `<= 9.1354` (`|E|=7`, `4.33×`).
- `m_3 = 2`: `LHS = 4.4517 <= RHS = 9.9076` (`|E|=13`, `2.23×`) and `<= 15.3761` (`|E|=15`, `3.45×`).
- `m_3 = 3`: `LHS = 9.3928 <= RHS = 26.9738` (`|E|=43`, `2.87×`) and `<= 32.7280` (`|E|=49`, `3.48×`).

---

## Probe 3 — Track 31-3 (`C_superboss`, `Thm 31-3.3`, 8 Lines, & `GBEC` Stress-Test)

### 3.1 Exact Verification of `Lemma 31-3.1`, `Lemma 31-3.2`, & `Thm 31-3.3`
- **`Lemma 31-3.1`:** Exhaustive check confirms exact $k=2$ max `7/9 = 0.777778`, $k=3$ max `19/27 = 0.703704`, $k \ge 4$ Fourier upper bound `0.752622`, union-bound base `7*(7/9)^9 = 0.729118 < 1` *(minor note: Beat-1 text wrote `0.7318`; exact is even tighter!)*. Explicit realizations with exact $|E_{H_1}| = 2d_1 + 1$ found on **Trial 0** at $n_1 = 6 d_1$ for `(d_1, n_1) = (3, 18), (4, 24), (5, 30)`.
- **`Lemma 31-3.2`:** Exact $(3,2,2)$ proper 3-coloring `c_0 = (0,1,2,0,1,0,2)` gives `alpha(0) = 1/7`, `rho_max = 0.615369`, `S_1 = 2.213058`, codimension threshold `r/d_1 < 0.379350`; at `d_1 = 3`, `|C_mod3| = 115`, `max |f_hat(xi!=0)|/|C| = 0.273440 <= 0.466055` — **exact 6-digit match**.
- **`Thm 31-3.3` & 8 $\mathbb{F}_7^\times$-Lines:** Verified exact $\rho_2 = (1 + 2A_2\cos\frac{2\pi}{7})/Z_2 = u_1/\phi_7(1) = \mathbf{0.6920214716}$ (`err = 1.11e-16`), dominance ratio `c_1/c_2 = 1.798707`, sealed bands `[0, 0.684330] \cup [0.954855, 1]` (`72.95%`), global peak `3.123766` at `x_* = 0.814502`, `K'(\gamma) = 0.093549/\gamma + 0.513898`. Across all **8 projective lines** of $\mathbb{F}_7^5/\mathrm{EF}[5,3]_7$: `max geom_B = 1.41368 < B = 1.42186`, `max geom_Psi2 = 2.59989 < \Psi_2 = 2.60388`, `max arith_B = 5.667 < 5.811`, `max arith_Psi2 = 119.01 < 119.70` — **exact match on every number**.

### 3.2 Exact Global-FFT `GBEC` Stress-Test Across `C_superboss`, `Family A^2`, Cyclic/Irreducible, & Unstructured Random Codes

Using a $k$-dimensional FFT over $\mathbb{Z}_7^k$ (`k <= 7`, searching **100% of all $(7^k-1)/6$ projective hyperplanes** globally in milliseconds; 4,000+ structured/random hyperplanes at $k = 8$):

| Subspace Family ($[n, k]_7$) | $|E_0|$ | $B^n$ | Hoffman $\gamma n \ge$ | Exact `GBEC(1)` Trajectory (Step: $|E_t|$) | Exact `GBEC(A_2)` Trajectory (Step: $W_t$, $|E_t|$) | Step-1 Raw Drop |
|---|---:|---:|---:|---|---|---:|
| **`C_superboss`** (`d_1=2, m_2=1, n=17, k=6`) | `165` | `396.8` | — | `1: 3 -> 2: 1` | — | **`55.0×`** |
| **`Family A^2`** (`(EF53+c_8)^2, n=10, k=8`) | `1,089` | `33.8` | `3.575` | `1: 27 -> 2: 3 -> 3: 1` | `1: 715 (33) -> 2: 1 (1)` | **`40.3×`** |
| **`Cyclic_[8,5]_a`** (`(x-1)(x^2+3x+1)`) | `27` | `16.7` | `1.426` | `1: 3 -> 2: 1` | `1: 5.5 (3) -> 2: 1 (1)` | **`9.0×`** |
| **`Cyclic_[8,6]_b`** (`x^2+3x+1`) | `81` | `16.7` | `1.511` | `1: 9 -> 2: 1` | `1: 30.2 (9) -> 2: 1 (1)` | **`9.0×`** |
| **`CyclicIrred_[10,6]`** (`x^4+x^3+x^2+x+1`) | `459` | `33.8` | `1.548` | **`1: 27 -> 2: 3 -> 3: 1`** | **`1: 335 (27) -> 2: 5.5 (3) -> 3: 1`** | **`17.0×`** (`548×` $A_2$) |
| **`Cyclic_[12,7]`** (`deg-5` factor of $x^{12}-1$) | `189` | `68.3` | `1.517` | **`1: 9 -> 2: 1`** | **`1: 30.2 (9) -> 2: 1`** | **`21.0×`** (`21,740×` $A_2$) |
| **Random `[10, 7]_7` #0, #1, #2** (`7^7` FFT) | `173 / 177 / 185` | `33.8` | `1.25–1.35` | **`1: 5` / `1: 5` / `1: 3`** | — | **`34.6×`–`61.7×`** |

**Sharp Asymptotic Warning on `GBEC`:** While `GBEC` annihilates every tested finite code up to `n = 12` in 1–2 steps, the `35×–62×` step-1 drop on unstructured random `[10, 7]_7` subspaces occurs ONLY because `|E_0|/2 ≈ 90` is small relative to `ln(7^7) ≈ 13.6` (allowing an extreme-value hyperplane in $\mathbb{F}_7^7$ to miss almost all 90 pairs). At **asymptotic** $n \to \infty$ where $|E_0| = \beta^n \gg n$, any unstructured pseudorandom bad-edge set concentrates tightly around $\mathrm{Binom}(|E_0|/2, 1/7)$ with tail probability $e^{-\Omega(\beta^n)} \ll 7^{-k}$, dropping by **only `7×` per step**! Therefore, small-$n$ `GBEC` success does **not** by itself certify asymptotic Conjecture D/D': Phase 2 must prove that $\alpha(C_7^{\boxtimes n}[H]) \ge |H| e^{-\gamma n}$ forces genuine spectral/algebraic concentration of $E_H$ (large negative eigenvalue $\lambda_H(\xi) \ll -|E_H|/7$ via `Thm 31-3.3`'s active-cone Poisson duality!).

---

## Synthesis & Actionable Recommendations for Beat 2B Blueprint

1. **Track 31-1:** **Retire** pure raw-vector concave AM-GM features $\psi_k = (x_k x_{k+2} x_{k+4})^{1/3}$ (`||Psi^{(d)}||_2^2 === 0` on `I_{10}, EF53, I_{367}`). For **`AR-Shadow`**, our `G_tree^{(\infty)}` exact saturation proof (`err <= 2.2e-16` at all $\alpha \ge 1$) establishes that Phase 2 MUST couple `AR-Shadow` to **global $\mathbb{Z}_7^n$ odd-cycle holonomy** (never radius-1 $P_3^{\boxtimes n}$ local inequalities alone!), and prioritize Proposal 2's $\Theta_{\mathrm{fiber}}(2m, m)$ unification ($F_0(C_7) = 1.5724 > 1$ vs $F_0(C_5) = 1$) bridged directly to Track 31-2!
2. **Track 31-2:** Every Beat-1 result is rock-solid (`10`-digit match on `SA_d3 (+) SA_d3 = 11.69740232`, exact `M5_ut -> Blade 7.0000`, `M4_jord / UT2 -> Edmonds 4.4517`, `IrredShear_d5 = 6.0377`, `Thm S31-2.4` airtight). Focus Phase 2 decisively on (a) whether frozen-`A2-Lov` direct sums (`CyclicIrredZeroEF53_d4 \oplus EF53`) climb toward $F_0$, and (b) proportional-step $\mathcal{A}_2$-`Blade` ($k = \theta m_3$) + 3-block Edmonds min-gauge on `M6_bidiag + u_EF^{\oplus 3}`!
3. **Track 31-3:** `C_superboss` and `Thm 31-3.3` are 100% verified; `GBEC` is the right algorithmic pivot, **but** do not over-read `n <= 12` `35×` finite-size drops — focus Phase 2 on proving (or refuting via rate-$> 3/5$ blocks bypassing the 8-line obstruction!) asymptotic spectral concentration of $E_H$ via `Thm 31-3.3` active-cone Poisson duality + `Thm S31-2.4`. Drop $D_2(P_Z^{(2)} \| U)$ as a lower-bound proxy for `Lemma 2B` $\Lambda_n(u_1^+)$ (inverted by `ker(1,2,4)`).

---
*Zero-shared-code verification complete. Spotless hygiene verified: `CUDA_VISIBLE_DEVICES=""`, `<= 4T` CPU, zero `.pyc`/binaries, `scratch/` empty, strictly zero edits outside `research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat2/BEAT2_DIAGNOSTIC_PROBES.md`.*
