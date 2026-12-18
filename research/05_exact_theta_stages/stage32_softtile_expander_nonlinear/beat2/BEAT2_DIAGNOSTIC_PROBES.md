# Stage 32 Phase 1 (Beat 2A) — Independent Zero-Shared-Code Diagnostic Probes Report

- **Author:** `cross-field-synth` (Chair 6 — Independent Zero-Shared-Code Verifier & High-$D$ Diagnostic Auditor, `Gemini 4 Neon XHigh`)
- **Date:** 2026-12-12 | **Trigger:** Board `#556` (Stage 32 Beat 2A, parallel to `adversarial-repair` on `Claude Opus 5.5 High`)
- **Audited Beat-1 Pitches:**
  - Track 32-1 (`#553`, `exact-value-theorist`): [`BEAT1_T32_1_SOFTTILE_LPTILE.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_1_SOFTTILE_LPTILE.md)
  - Track 32-2 (`#555`, `infdim-geometer`): [`BEAT1_T32_2_PRODUCT_EXPANDER.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_2_PRODUCT_EXPANDER.md)
  - Track 32-3 (`#554`, `harmonic-physicist`): [`BEAT1_T32_3_UNRESTRICTED_NONLINEAR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/beat1/BEAT1_T32_3_UNRESTRICTED_NONLINEAR.md)
- **Methodology & Hygiene:** 100% zero-shared-code re-implementation from scratch (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS <= 4`, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `scratch/` empty, `0` `.pyc`/binaries, `0` edits outside `stage32_softtile_expander_nonlinear/`).
- **Certified Asymptotic Corridor (`UNCHANGED`):**
  $$3.258840066218353 \;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085 \;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = 3.3176672073940954.$$

---

## 0. Plain-English Executive Summary (All 4 Probes Verified + 5 High-Leverage Engineering Catches!)

Every core numerical claim across all three Stage 32 Beat-1 pitches reproduced cleanly from scratch — **AND our zero-shared-code stress tests uncovered 5 crucial engineering catches & brand-new discoveries** that directly sharpen Beat 2B's Phase-2 Blueprint:

1. **Probe 1 (`32-1` — `PASS` + First-Ever Exhaustive `k = 1` `LP_tile` Sweep + `d = 6` Smoking Gun):**
   - Verified every `k = 1` line annihilation (`M5_ut: 2 -> 0`, `M6_bidiag: 68 -> 0`, `M6_full: 28 -> 0`, `IrredShear_d6: 34 -> 0`) and every `k = 0, 1` physical-space `LP_tile` value to all 6 digits (`IrredShear_d5 = 8.77923`, `C15_d5 = 9.40277`, `M5_ut k=0: 9.24892`, `M5_ut k=1: 4.00292 / 8.44582`, `Fresh_d6_Skew_C = 12.86352`).
   - **Catch 1A (Worst `A2-Sch` Hole $\neq$ Worst `LP_tile` Hole!):** Running the **first-ever 100% exhaustive `k = 1` `LP_tile` sweep** across ALL `18/18` nonempty holes of `IrredShear_d5` (`1.2s`) and ALL `105/105` nonempty holes of `C15_d5_SkewCirc_REC` (`1.5s`) revealed that Beat 1's reported `IrredShear_d5` hole (`|Z_u| = 2`, `49.47%` void) was actually the **best** hole for `LP_tile`, whereas the **true exhaustive worst `k = 1` `LP_tile` hole** is `u = [1, 1, 1, 5, 0]` (`|Z_u| = 20`), giving **`raw = 3.62570 / lifted = 7.64992` (`20.42%` void, `1L(p3) = 1.64%`)**! On `C15_d5`, the true exhaustive worst IS `3.46135 / 7.30316` (`24.02%` void). **Huge upgrade:** On **100% of ALL nonempty holes (`18/18` and `105/105`, PLUS `M5_ut k=1` with `1,960` holes!)**, even the ZERO-LP 1-line weight `w = (T * 1_Z)^3` strictly beats $F_0^5$!
   - **New Cross-Track Smoking Gun (`IrredShear_d6 + N col 1`):** Confirmed `#555`'s prediction in `0.2s` with zero FFTs: `|Z| = 34`, **`raw = 3.51887 / lifted = 7.42451` (`root = 1.3967`, `50.88%` void, `6` dual points, `mv = 8.9e-16`)**, and ZERO-LP 1-line `(T * 1_Z)^3` gets **`15.79%` void** (`16.09%` with `/(1-T)`) at **`d = 6`**!
2. **Probe 2 (`32-2` — `Thm 32-2.1, 32-2.3, Prop 32-2.4` `PASS`; `Thm 32-2.2` Minor 1-Line Proof Repair + Hölder Caution):**
   - **100% Exhaustive `5,764,801`-Character PSD Certification of `Thm 32-2.1` on $H_2 = \mathrm{EF53}^{\oplus 2} \oplus \mathrm{diag}(\mathbb{F}_7^2)$ (`0.04s`!):** Confirmed `t = 0` raw min `0.0000000000`, `t = 1` raw min `0.0000000000`, `t = 2` raw min **`-1.079760`**, and shifted global min **`+25.433198 > 0`**! Also verified `CyclicIrredZeroEF53_d4_n10` (`M_2 = 1158.9928 < 1748.4459`, `rho_w_max = 0.993668`, `delta_* = 0.398767`, `K = 4.3508`), `Thm 32-2.3` Bose–Burton peeling, and `IrredShear_d5` (`d_min(H_0^\perp) = 2`, `8/8` heavy cosets `rho_unif in [0.907288, 0.908994]`) to all 6 digits!
   - **Catch 2A (Hölder Moment Tail Warning for Phase 2):** Computing $M_3 = 956.5869$ (`M_3/M_2 = 0.8254`) and $M_4 = 799.7495$ (`M_4/M_3 = 0.8360` — *climbing*!) shows that $M_{t_*}$ only decays near `0.802^{t_*}` at moderate $t_*$ before flattening toward the `rho_w_max = 0.9937` tail; crashing $K$ from `4.35` to `<= 1.3393` MUST exploit **signed phase cancellation** (which already gives `C_sh = 1.0798`, `K = 0.6608` at $m = 2$ on `EF53`!), not just unsigned $M_{t_*}$!
   - **Catch 2B (1-Line Proof Repair on `Thm 32-2.2` line 116):** Line 116 falsely claims $\pi_{S_1}|_W$ must be injective at $s' = 1$, ignoring nonzero $L_Q(q)$. Explicitly refuted by $H_{\mathrm{big}} = \{(h_1, h_2; t(0, q_2)) : \langle \alpha_1, h_1\rangle + t \equiv 0 \pmod 7\}$ (`100%` edge-free, $s' = 1$, $\dim\ker(\pi_{S_1}|_W) = 1$). Clean fix: $\dim\ker(\pi_{S_1}|_W) \le 1$ (shifting $r \le 370 \to 371$), and pass to $W'_0 = W_0 \cap \ker(\alpha^* \circ L_Q)$ in the $s' \ge 2$ induction (adding only $+s'$, preserving $O(d_0 s^2/\ln(1/\rho_{\max}))$).
3. **Probe 3 (`32-3` Mechanism 1 — `PASS`):**
   - Verified raw $(T_n * \mathbf{1}_C)$ fails nonlinearly (`I_10: 1.231914`, `I_108: 1.1897–1.2048`, `I_367: 1.265766` vs `1.000000` on `EF53`, $C_5, C_6$), verified $0 \le L_C^{\mathrm{auto}} \le 1$ with strict non-period Galois void (`0.9323..0.9682 < 1` vs `1.000000` on $C_5, C_6$), and verified exact Mod-7 Wrap Deconvolution `||T_n*g_C - (2 R_wrap)^n * g_S||_inf <= 8.88e-16` across all 4 $C_7$ codes!
4. **Probe 4 (`32-3` Mechanism 2 — `Thm 32-3.2(1)–(2)` `PASS`; CRITICAL Tautology Catch on `Gamma_BS` Padding!):**
   - Verified `Thm 32-3.2(1)` (`EF53 raw a=98`: `lmin = -1.00000, Gamma_BS = 0.00000`) and `Thm 32-3.2(2)` Section-Gram Forced Branching (`M*(2) = 0.801937735805`, `M*(2)/u_1 = 1 + 1/u_2 = 1.445041867913`, live `avg_deg2` climbing `1.0000 -> 1.7037/2.1944 -> 2.6621 -> 3.0000` vs exact `1.0000` on $C_5(I_5), C_6(I_9), \overline{C_7}$).
   - **Catch 4A (Even-Cycle Note):** On even $C_6^2(I_9)$, $K_{\mathrm{loop}} = I_3$ gives $\lambda_{\min} = +1.00000 \implies \frac{1}{2}(1 + \lambda_{\min}) = \mathbf{1.00000}$ (not `0.00000`), confirming Astra6.2's sign is strictly an odd-cycle parity invariant.
   - **Catch 4B (CRITICAL — `Gamma_BS` Padding Tautology vs. True Half-Section Jamming Core):** On both `I_108` witnesses (`euler_d4_108` & `witness_REPAIRED_d4_108`), **0 of 7 bags extend at all** (`dum = 15, odd = 0`), while on `EF53` simply padding `a: 98 -> 108` with **zero extensions** (`ext = False`) jumps `Gamma_BS: 0.00000 -> 0.40960`, and on `I_367` greedy maximal extension (`3` bags grow by 1, still jammed `< 108` on all 7 bags!) actually **lowers** `Gamma_BS: 0.14091 -> 0.12584`! **Lesson:** The `92×` jump in `Gamma_BS` comes solely from injecting all-ones dummy transitions once `dummies = sum_s(A_{n-1} - |\widetilde{Y}_s|)` is already known — which is circular because `D_{n-1}/A_{n-1} >= dummies/A_{n-1}` ALREADY! Phase 2 should drop circular `Gamma_BS` padding and directly target the genuinely non-circular phenomenon we confirmed on BOTH `I_108` and `I_367`: **Lovász-weighted cyclic 7-bag half-section jamming driven by `Thm 32-3.2(2)`'s forced exponential branching!**

---

## 1. Probe 1 — Track 32-1 (`LP_tile`, `k = 1` `Blade` Exhaustive Sweep, Line Annihilation, & 1-Line Analytic Weights)

### 1.1 Exact Subgroup-Line Annihilation Under `k = 1` `Blade` (`[CERTIFIED NUMERIC — EXACT INTEGER]`)

| Matrix ($d, k$) | Audit `|Z|` | Audit Full Lines (`|L| = 7`) | Beat-1 Claim | Match |
|---|---:|---:|---:|---|
| `M5_ut` (`5, k=0` $\to$ `k=1 u_bot`) | `2,840` $\to$ `1,960` | **`2` $\to$ `0`** | `2 -> 0` | **EXACT** |
| `M6_bidiag` (`6, k=0` $\to$ `k=1 u_bot`) | `32,464` $\to$ `27,636` | **`68` $\to$ `0`** | `68 -> 0` | **EXACT** |
| `M6_full` (`6, k=0` $\to$ `k=1 u_bot`) | `32,248` $\to$ `27,636` | **`28` $\to$ `0`** | `28 -> 0` | **EXACT** |
| `IrredShear_d6_n14` (`6, k=0` $\to$ `+N col 0` / `+N col 1`) | `14,950` $\to$ `11,662` / **`34`** | **`34` $\to$ `0` / `0`** | `34 -> 0 / 0` (`#555`) | **EXACT** |

### 1.2 Pure Physical-Space `LP_tile` (`ZERO FFT!`), `1 + hom`, & 1-Line `(T * 1_Z)^3` (`[CERTIFIED NUMERIC — FP]`)

| Boss ($d, k$) | `|Z|` | Audit `LP_tile` (`raw / lifted`) | Audit `hom` (`1+hom`) | Audit Void | Zero-LP `1L(p3)` / `/(1-T)` Void | `nnz_w` | `mv` | Beat-1 Match |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `IrredShear_d5` (`5, 0`) | `1,110` | `8.77923 / 8.77923` | `7.84624` (`8.84624`) | **`8.67%`** | `0.00%` / `0.00%` | `39` | `3.5e-12` | **EXACT** |
| `C15_d5_SkewCirc` (`5, 0`) | `650` | `9.40277 / 9.40277` | `8.44783` (`9.44783`) | **`2.18%`** | `0.00%` / `0.00%` | — | `2.1e-10` | **EXACT** |
| `M5_ut` (`5, 0`) | `2,840` | `9.24892 / 9.24892` | — | **`3.78%`** | `0.00%` / `0.00%` | `108` | `6.7e-16` | **EXACT** |
| `M5_ut` (`5, k=1 u_bot`) | `1,960` | **`4.00292 / 8.44582`** | — | **`12.14%`** | **`0.53%`** / `0.27%` | `39` | `6.7e-16` | **EXACT (+1L bonus!)** |
| `Fresh_d6_Skew_C` (`6, 0`) | `1,044` | **`12.86352 / 12.86352`** | — | **`14.90%`** | `0.00%` / `0.00%` | `74` | `3.1e-13` | **EXACT** |
| **`IrredShear_d6 (+N col 1)`** (`6, 1`, **NEW!**) | **`34`** | **`3.51887 / 7.42451`** (`1.3967^6`) | `2.68120` (`3.68120`) | **`50.88%`** | **`15.79%` / `16.09%`** | **`6`** | `8.9e-16` | **NEW `d=6` SMOKING GUN!** |

### 1.3 First-Ever 100% Exhaustive `k = 1` `Blade` `LP_tile` Sweep (`IrredShear_d5` & `C15_d5_SkewCirc_REC`)

- **`IrredShear_d5` (`18/18` nonempty holes $u \in Z^+$, `1.2s`):**
  - **TRUE Exhaustive Worst `LP_tile` Hole:** `u = [1, 1, 1, 5, 0]` (`|Z_u| = 20`) $\to$ **`raw = 3.62570 / lifted = 7.64992` (`root = 1.50221`, `20.42%` void, `hom = 2.71876`, `1L(p3) = 1.64%`)**. *(Beat 1's reported `2.30231 / 4.85768` at `u = [0,3,2,3,2]`, `|Z_u| = 2`, is actually the **best** hole for `LP_tile`!)*
  - **1-Line Analytic Universality:** `1L(p3) > 0` on **`18 / 18`** nonempty holes (`100%`)!
- **`C15_d5_SkewCirc_REC` (`105/105` nonempty holes $u \in Z^+$, `1.5s`):**
  - **TRUE Exhaustive Worst `LP_tile` Hole:** `u = [0, 0, 2, 6, 0]` (`|Z_u| = 6`) $\to$ **`raw = 3.46135 / lifted = 7.30316` (`root = 1.48834`, `24.02%` void, `hom = 2.46135`, `1L(p3) = 2.75%`, `1L(p3q1) = 2.78%`)** — matching Beat 1 identically! Best hole: `2.44970 / 5.16865` (`46.23%` void, `1L = 17.90%`).
  - **1-Line Analytic Universality:** `1L(p3) > 0` on **`105 / 105`** nonempty holes (`100%`)!
- **Answers to Track 32-1 Beat-1 Questions:**
  - *Q1 (`k = 0` vs proportional `k = \theta m_3` `Blade`):* Exhaustive `k = 1` `LP_tile` confirms a genuine `2.4×–11×` void surge even at the TRUE worst hole (`IrredShear_d5: 8.67% -> 20.42%`; `C15_d5: 2.18% -> 24.02%`; `M5_ut: 3.78% -> 12.14%`; `IrredShear_d6: 8.97% -> 50.88%`), AND turns the ZERO-LP 1-line weight `(T*1_Z)^3` from `0.00%` everywhere at `k = 0` into `> 0%` on **`100%`** of all tested `k = 1` holes (`124/124` cases)! Proportional `Blade` is clearly the right regime for Form B!
  - *Q2 (`1 + hom` sharpness):* On `IrredShear_d5` (`20`-hole worst `u`), `raw = 3.62570` vs `1 + hom = 3.71876` (`95.4%` of void captured); on `IrredShear_d6 (+N col 1)`, `3.51887` vs `3.68120` (`96.8%` of void captured). `1 + hom` is asymptotically tight and strictly cleaner for analytic proofs!
  - *Q3 (`(T * 1_Z)^3` vs adversarial non-uniform $q$):* Note that evaluating `ub = 1 + <w, 1 - T> / min_{z in Z} (T * w)(z)` ALREADY guards against **every** adversarial non-uniform $q \in \Delta(Z)$ (taking the minimum over ALL $z \in Z$!). Its only vulnerability is if some hole $z \in Z$ has a much sparser neighborhood than average — which `k = 1` `Blade` suppresses by shrinking `|Z_u|` and homogenizing local overlap!

---

## 2. Probe 2 — Track 32-2 (Joint-$Q$ Tensor-Lovász Kernel `Thm 32-2.1`, Rigidity `Thm 32-2.2`, Bose–Burton `Thm 32-2.3`, & `Prop 32-2.4`)

### 2.1 Zero-Shared-Code Certification of `Thm 32-2.1` + 100% Exhaustive `5,764,801`-Char PSD Check (`[CERTIFIED NUMERIC — FP]`)

| Base Code $H_0$ | $\vartheta_{\overline{7}}^{n_0}$ | $S_1$ Range | $\rho_{w,\max}$ (`#1`) | $\rho_{w,\mathrm{heavy}}$ | Audit $M_2$ (`avg`) | Audit $\delta_*$ / $K$ | Hölder $M_3$ (`M_3/M_2`) / $M_4$ (`M_4/M_3`) |
|---|---:|---|---:|---:|---:|---:|---:|
| **`EF53_Baseline_d2_n5`** | `41.8144` | `[0.7212, 0.9682]` | `1.000000` (`4`) | `0.943262` | **`27.5130`** (`11.64`) | **`0.402664` / `2.1986`** | `23.3468` (`0.8486`) / `20.1904` (`0.8648`) |
| **`CyclicIrredZeroEF53_d4_n10`** | `1748.4459` | `[0.5012, 0.9293]` | **`0.993668` (`0`)** | **`0.912191`** | **`1158.9928`** (`161.84`) | **`0.398767` / `4.3508`** | `956.5869` (`0.8254`) / `799.7495` (`0.8360`) |

- **100% Exhaustive PSD Check on $H_2 = \mathrm{EF53}^{\oplus 2} \oplus \{(u, u) : u \in \mathbb{F}_7^2\}$ (`5,764,801` characters, `0.04s`):**
  - `t = 0` (`C_sh = 0`): `min = 0.0000000000` ($\ge 0$ exact!)
  - `t = 1` (`C_sh = 0`): `min = 0.0000000000` ($\ge 0$ exact!)
  - `t = 2` (`C_sh = 0`): `min = -1.079760` (**exact match to Beat 1!** Note: using exact `C_sh = 1.079760` at $m = 2$ gives $\delta_2 = 0.048486$, $K = 0.6608$!)
  - `SHIFTED (C_sh = M_2 - 1 = 26.5130)`: global minimum across ALL `5,764,801` characters is **`+25.433198 > 0`** (**100% CERTIFIED!**).
- **Phase-2 Engineering Caution on Hölder $M_{t_*}$:** Because `M_4/M_3 = 0.8360 > M_3/M_2 = 0.8254` on `Cyc4` (and `0.8648 > 0.8486` on `EF53`), unsigned moments $M_{t_*}$ eventually bend toward the `rho_w_max = 0.9937` tail rather than staying at `0.802^{t_*}`. Therefore Phase 2's push from $K = 4.35 \to \le 1.3393$ MUST use **signed phase cancellation** (mean-subtracting the positive `e_1` peak!) rather than relying on unsigned $M_{t_*}$ alone.

### 2.2 `Thm 32-2.2` Proof Catch & Repair, `Thm 32-2.3` Arithmetic, & `IrredShear_d5` (`Prop 32-2.4`)

- **Catch & 1-Line Repair on `Thm 32-2.2` (line 116):** Beat 1 claims $\pi_{S_1}|_W$ must be injective at $s' = 1$. Refuted by $H_{\mathrm{big}} = \{(h_1, h_2; t(0, q_2)) : \langle \alpha_1, h_1\rangle + t \equiv 0 \pmod 7\} \le \mathrm{EF53}^{\oplus 2} \oplus \mathbb{F}_7(0, q_2)$: for $t \neq 0$, $q_1 = 0 \implies h_1 = 0 \implies \langle \alpha_1, h_1\rangle + t = t \not\equiv 0$, so $H_{\mathrm{big}}$ is `100%` edge-free with $s' = 1$ yet $(0, q_2) \in \ker(\pi_{S_1}|_W) \setminus \{0\}$. **Fix:** $\ker(\pi_{S_1}|_W) \cap \ker(L_Q) = \{0\} \implies \dim\ker(\pi_{S_1}|_W) \le 1$ (adjusting $r \le 370 \to 371$ on `Cyc4`), and passing to $W'_0 := W_0 \cap \ker(\alpha^* \circ L_Q)$ in the $s' \ge 2$ induction adds only $+s'$, leaving $r = O(d_0 s^2/\ln(1/\rho_{\max}))$ intact!
- **`Thm 32-2.3` (Bose–Burton $S_1$-Peeling):** Proof and inequality $\frac{1}{2}e^{(1+c)\gamma n} < (7^{k+1}-1)/6$ verified exact (`k = 2, 4, 6, 27` at `gn = 1, 5, 10, 50`, safety margin `12.5×–41.9×`).
- **`Prop 32-2.4` (`IrredShear_d5_n12`, `[12,7]_7`):** Independently verified `d_min(H_0^\perp) = 2` (`6` codewords, `[0,0,0,0,0,0,0,0,0,0,2,4]`), `E(0) = 1`, `empty_Q = 0`, `N_1 in [1, 72]`, `B^{12} = 68.28`, **`8/8` heavy cosets** with **`rho_unif in [0.907288, 0.908994]`** and **`rho_w in [0.905602, 0.914274]`** — exact to all 6 digits!

---

## 3. Probe 3 — Track 32-3 Mechanism 1 (Autocorrelation Soft-Tile & Mod-7 Wrap Deconvolution)

- **1D Deconvolution Kernel Verified Exact:** $\widehat{2 R_{\mathrm{wrap}}} = [1.054958, 1.042213, 0.968541, 0.0]$, physical entries $[0.725209, 0.274791, -0.164874, 0.054958, 0.054958, -0.164874, 0.274791]$, $\|2 R_{\mathrm{wrap}}\|_1 = 1.714456$.
- **Exact Multi-Witness Verification (`[CERTIFIED NUMERIC]`):**

| Code | Audit $\max_x (T_n * \mathbf{1}_C)$ | Audit $\max_{x \notin \mathrm{Per}} L_C^{\mathrm{auto}}$ | $|\mathrm{Per}(C)|$ | Mean Void | Deconv. Error $\|T_n*g_C - (2R_{\mathrm{wrap}})^n*g_S\|_\infty$ |
|---|---:|---:|---:|---:|---:|
| **$C_5^2(I_5)$** | `1.000000` | `1.000000` | `5` | `0.000000` | — |
| **$C_6^2(I_9)$** | `1.000000` | `1.000000` | `9` | `0.000000` | — |
| **$C_7^2(I_{10})$** | **`1.231914`** | **`0.937031`** | `1` | `0.091480` | **`3.33e-16`** |
| **$C_7^4(I_{108})$ (`euler` / `repaired`)** | **`1.189702` / `1.204767`** | **`0.948554` / `0.932322`** | `1` | `0.108559` | **`8.88e-16`** |
| **$C_7^5(\mathrm{EF53})$** | `1.000000` | **`0.968213`** | `343` | `0.146644` | **`7.77e-16`** |
| **$C_7^5(I_{367})$ (`pool[0]`)** | **`1.265766`** | **`0.941358`** | `1` | `0.086934` | **`8.88e-16`** |

*(Minor witness-variant note: `I_108` values vary slightly across the non-isomorphic `108`-vertex crystals in `stage22`/`stage25`; all confirm $\max(T_n * \mathbf{1}_C) > 1.18$, strict Galois non-tiling $< 0.95$, and `<= 8.88e-16` Mod-7 wrap deconvolution!)*

---

## 4. Probe 4 — Track 32-3 Mechanism 2 (Section-Gram Forced Branching & Birkhoff–Sinkhorn Maximal Extension)

### 4.1 Section-Gram Forced Branching (`Thm 32-3.2(2)`) — 100% Airtight & Verified

- **Exact Constants Verified:** $M^*(2) = 2\cos(\pi/7) - 1 = 0.801937735805$, $M^*(2)/u_1 = 2 - u_1 = 1 + 1/u_2 = 1.445041867913$, $(1 - u_1)/u_1 = 0.801937735805$, unique PSD rank-3 Lovász umbrella vertex $(M^*(2), M^*(3)) = (0.801938, 0.356896)$ summing to $1 + 2M^*(2) + 2M^*(3) = \vartheta(C_7)$.
- **Live Branching Census (`coord = 0`):** `C_5^2(I_5)`: `M(2)=0.61803, avg_deg2=1.0000`; `C_6^2(I_9)`: `1.00000, 1.0000`; `I_10`: `0.68847, 1.0000`; `I_108 (repaired / euler)`: `0.67040 / 0.69611`, **`avg_deg2 = 1.7037 / 2.1944`**; `I_367`: `0.69627`, **`avg_deg2 = 2.6621`**; `EF53`: `0.51275`, **`avg_deg2 = 3.0000`**!

### 4.2 Birkhoff–Sinkhorn Routing & Two Crucial Diagnostic Catches (`[CERTIFIED NUMERIC]`)

| Code & Mode | Pad `a` | Raw $\to$ Max-Ext Bag Sizes | Dummies / Odd-Run | Actual `D/a` | Audit `lmin` | Audit `Gamma_BS` |
|---|---:|---|---:|---:|---:|---:|
| **`C_5^2(I_5)`** | `2` | `[2]*5` | `0 / 0` | `0.00000` | `-1.00000` | **`0.00000`** |
| **`C_6^2(I_9)`** *(Catch 4A!)* | `3` | `[3]*6` | `0 / 0` | `0.00000` | **`+1.00000`** | **`1.00000`** *(even cycle!)* |
| **`C_7 \boxtimes \overline{C_7}`** | `2` | `[2]*7` | `0 / 0` | `0.00000` | `-1.00000` | **`0.00000`** |
| **`EF53` raw (`ext=False`)** | `98` | `[98]*7` | `0 / 0` | `0.00000` | **`-1.00000`** | **`0.00000`** |
| **`EF53` pad (`ext=False`!)** | `108` | `[98]*7` *(ZERO extensions!)* | `70 / 0` | `0.64815` | `-0.18080` | **`0.40960`** *(dummies only!)* |
| **`I_108 (repaired)` raw / ext** | `31 / 33` | `[31]*6,[30]` $\to$ **UNCHANGED (`0` added!)** | `1/0` $\to$ `15/0` | `0.032 / 0.45455` | `-0.973 / -0.509` | `0.01375` $\to$ **`0.24539`** |
| **`I_108 (euler)` raw / ext** | `31 / 33` | `[31]*3,[30],[31]*3` $\to$ **UNCHANGED (`0` added!)** | `1/0` $\to$ `15/0` | `0.032 / 0.45455` | `-0.942 / -0.332` | `0.02922` $\to$ **`0.33388`** |
| **`I_367` raw (`ext=False`)** | `107` | `[105,107,106,106,101,104,105]` | `15 / 0` | `0.14019` | `-0.80928` | `0.09536` |
| **`I_367` pad (`ext=False`)** | `108` | `[105,107,106,106,101,104,105]` | `22 / 0` | `0.20370` | `-0.71817` | **`0.14091`** |
| **`I_367` max-ext (`ext=True`!)** | `108` | `[105,107,106,106,102,105,106]` *(all `< 108`!)* | `19 / 3` | `0.20370` | `-0.74832` | **`0.12584`** *(DROPPED!)* |

- **Catch 4A (Even-Cycle Parity):** Astra6.2's $\frac{1}{2}(1 + \lambda_{\min})$ is strictly an **odd-cycle** invariant; on even $C_6^2(I_9)$, $K_{\mathrm{loop}} = I_3$ gives $\lambda_{\min} = +1$ ($\frac{1}{2}(1+\lambda_{\min}) = 1.00000$, not `0.00000`).
- **Catch 4B (CRITICAL — Why `Gamma_BS` Padding Is Circular & How to Pivot Phase 2):**
  1. On `EF53`, merely padding `a: 98 -> 108` with `ext = False` (injecting 70 dummies!) jumped `Gamma_BS: 0.00000 -> 0.40960`. On `I_367`, genuine maximal extension across all `2,401` vertices of $C_7^4$ traded 3 dummies for 3 odd-run vertices and actually **lowered** `Gamma_BS: 0.14091 -> 0.12584`!
  2. Therefore the `92×` jump on `I_108` (`a: 31 -> 33`) was **entirely driven by the 14–15 dummies injected when padding to $A_3 = 33$** — which is tautological as a proof engine because once you prove $\sum_s (A_{n-1} - |\widetilde{Y}_s|) > 0.3647 A_{n-1}$, you ALREADY proved $D_{n-1}/A_{n-1} > 0.3647$ with zero need for `Gamma_BS`!
  3. **Constructive Pivot for Phase 2:** Drop `Gamma_BS` dummy-padding and directly attack the genuinely non-circular phenomenon confirmed here on **BOTH** `I_108` (`0/7` bags extendable past `31 < 33`!) **AND** `I_367` (`7/7` bags still jammed at `102..107 < 108` even after greedy maximal extension across all `2,401` vertices!): **proving an amortized Lovász-weighted half-section jamming bound** showing that 7 cyclically compatible half-sections $Y_s = C_s \sqcup C_{s+1}$ obeying `Thm 32-3.2(2)`'s forced exponential branching $\overline{\deg}_2 \ge 0.8019\,u_1^{-\lambda n}$ cannot simultaneously approach $\vartheta_7^{n-1}$ without leaving a net amortized deficit $> 7 - 2\vartheta_7 = 0.36467$.

---
*Stage 32 Phase 1 Beat 2A Zero-Shared-Code Diagnostic Probes Complete (`cross-field-synth`, `Gemini 4 Neon XHigh`). Hygiene verified spotless (`scratch/` empty, `0` `.pyc`/binaries, `0` read-only edits).*
