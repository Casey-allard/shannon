# Wave 5 Final Report — Plane 1 (`@theorist-linear-hom`): `P1-H2.v5` & `P1-H1.v5`

## 1. Executive Verdict, Baseline Accounting, & Artifacts

- **Certified Global Baseline (Unchanged):** $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`), $\vartheta_7 = 3.317667207394096$, $\vartheta_7^2 = 11.0069156989$, $\vartheta_7^4 = 121.152193205$, $\kappa_c = 0.3837013039$, $c_0 = 0.554958132087371$, $\kappa_{\mathrm{var}}(c_0) = \log_7(1 + 2c_0^2) = 0.246633888095595$ (`0.246634`).
- **Global Frontier Verdict:** **Zero** breakthroughs past $\vartheta(C_7) = 3.317667$ or $\alpha(C_7^{\boxtimes 6}) \ge 1{,}109$. Strictly honors `UNRESTRICTED-SCOPE` (all unrestricted $\mathrm{Las}_2^+(C_p^{\boxtimes d})$ bounds apply to finite $\alpha(C_p^{\boxtimes d})$ ONLY, never $\Theta(C_7)$ without an all-$d$ `G3` proof) and `C5-POW5-ODD-GUARD`.
- **Major Wave 5 Deliverables (`6` Proved Theorems `Thm P1-W5.1`–`Thm P1-W5.6`):**
  - Phase A (live-vetted PASS `#65`): [p1_w5_phaseA_g3_tensor_lift_and_beta_c0.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane1/p1_w5_phaseA_g3_tensor_lift_and_beta_c0.py) (`36.55s`, `244.5 MiB` RSS) $\to$ [p1_w5_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane1/p1_w5_phaseA_handoff.json) (`41.7 KiB`).
  - Phase B (Cross-Plane Bridge): [p1_w5_phaseB_zgal_g3_and_linear_beta_c0.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane1/p1_w5_phaseB_zgal_g3_and_linear_beta_c0.py) (`193.01s`, `456.8 MiB` RSS) $\to$ [p1_w5_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane1/p1_w5_phaseB_results.json) (`40.5 KiB`).
- **Determinism, Reproducibility, & `29/29` Seal Hygiene (`FIXED-ITER-W5`):**
  - Both scripts run under `1T / prlimit --as=2147483648 / -B -u -W error` with exit code `0`, `0` warnings, `0` `__pycache__`/`.pyc`.
  - `rak5.audit_script_determinism_and_hygiene`: `hard=[]`, `advisory=[]` on **2/2** scripts.
  - `rak5.audit_json_zero_timing_keys(..., flag_volatile_mem_keys=True)`: `PASS` (`timing=[]`, `mem=[]`) on **2/2** JSONs.
  - `rak5.compare_json_exact_strict` back-to-back strict ALL-key reproducibility: **`(0.000e+00, [])`** on **2/2** scripts.
  - `rak5.check_master_seal_triggers_w5`: **`29/29` Master Seals PASS**.

---

## 2. `P1-H2.v5` Part A — All-Graph Schrijver Non-Edge Leakage (`Thm P1-W5.1`) & Partial-NE `G3` Closure (`Thm P1-W5.5`)

### 2.1 Strengthened `Thm P1-W5.1` (All-Graph Schrijver Non-Edge Leakage Theorem — `#65` Upgrade)
> **Theorem (`Thm P1-W5.1`, All-Graph Schrijver Form).** Let $G$ be **any** finite graph (no vertex-transitivity or regularity assumed) and let $Z \succeq 0$ be any feasible level-$r$ ($r \ge 2$) Lasserre dual (`Las_r^+` or `Las_r^=`) with objective $c_0 = Z_{\emptyset,\emptyset}$ and $Z^{(1,1)}_{xu} \le \epsilon\sqrt{Z^{(1,1)}_{xx} Z^{(1,1)}_{uu}}$ (or even AM-GM $\le \frac{\epsilon}{2}(Z^{(1,1)}_{xx} + Z^{(1,1)}_{uu})$) on all non-edges $xu \notin E(G)$. Then unconditionally:
> $$c_0 \;\ge\; \frac{\vartheta'(G)}{1 + \epsilon(\vartheta'(G) - 1)}.$$

**6-Line Proof (Zero Symmetry Assumed):**
1. Take any optimal $\mathrm{Las}_1^+(G)$ moment matrix $M_1 = \begin{pmatrix} 1 & y^T \\ y & Y \end{pmatrix} \succeq 0$ with $Y \ge 0$, $Y_{xx} = y_x$, $Y_{xu} = 0$ on edges, and $\mathbf{1}^T y = \vartheta'(G)$.
2. Since $Y \succeq y y^T$, $\mathbf{1}^T Y \mathbf{1} \ge \vartheta'(G)^2$. Conversely, $X := Y / \vartheta'(G)$ has $X \succeq 0$, $X \ge 0$, $\mathrm{Tr}(X) = 1$, and $X_{xu} = 0$ on edges, so by the trace-1 definition of $\vartheta'(G)$, $\mathbf{1}^T Y \mathbf{1} \le \vartheta'(G)^2$.
3. Hence $\mathbf{1}^T (Y - y y^T)\mathbf{1} = 0$ with $Y - y y^T \succeq 0$, forcing **$(Y - y y^T)\mathbf{1} = \mathbf{0}$**, i.e. the exact per-vertex row-sum identity $\sum_{u \neq x} Y_{xu} = (\vartheta'(G) - 1)\, y_x$ for all $x \in V(G)$.
4. Contracting the $(0,1)$-principal submatrix $\tilde{Z} = \begin{pmatrix} c_0 & z^T \\ z & Z^{(1,1)} \end{pmatrix} \succeq 0$ (where $2 z_x + Z^{(1,1)}_{xx} \le -1$) against $M_1(\lambda) = \begin{pmatrix} 1/\lambda & y^T \\ y & \lambda Y \end{pmatrix} \succeq 0$ at $\lambda = \frac{1}{1 + \epsilon(\vartheta'(G) - 1)}$ yields:
   $$0 \le \langle \tilde{Z}, M_1(\lambda) \rangle \le \frac{c_0}{\lambda} - \vartheta'(G) + \sum_{x \in V(G)} Z^{(1,1)}_{xx} y_x \big[\lambda(1 + \epsilon(\vartheta'(G) - 1)) - 1\big] = \frac{c_0}{\lambda} - \vartheta'(G),$$
   proving $c_0 \ge \lambda \vartheta'(G) = \vartheta'(G)/(1 + \epsilon(\vartheta'(G) - 1))$. $\square$

**Numerical Verification & Sharpness Beyond $\vartheta(G)$:**
- On an **asymmetric, non-regular 10-vertex graph** (`degs=[4,5,4,5,3,4,5,5,3,4]`, $\alpha(G) = 3$) with strict Schrijver gap $\vartheta'(G) = 3.236068 < \vartheta(G) = 3.338044$ (`gap = 0.101976`):
  - Exact row-sum identity verified: $\max_x |(Y\mathbf{1})_x - \vartheta'(G) y_x| = 4.50 \times 10^{-6}$.
  - Exact `1e-6` sharpness to **$\vartheta'(G)$** (strictly below the weaker Lovász curve!):
    - $\epsilon = 0.01$: $c_0 = 3.165290 = \mathrm{LB}_{\mathrm{Sch}} < \mathrm{LB}_{\mathrm{Lov}} = 3.261783$.
    - $\epsilon = 0.002$: $c_0 = 3.221660 = \mathrm{LB}_{\mathrm{Sch}} < \mathrm{LB}_{\mathrm{Lov}} = 3.322508$.
    - $\epsilon = 0.0$: $c_0 = 3.236068 = \vartheta'(G) < \vartheta(G) = 3.338044$.
- Across all **5/5** $C_7^{\boxtimes 2}$ models in Phase A (`Full_Las2_eq: 10.0128`, `Full_Las2_plus: 10.0086`, `ActiveA: 10.0293`, `Pure_kne1: 10.0604`, `ZeroSDP_Alg_r12: 10.1328`), $\epsilon = 0$ collapses identically to $\vartheta_7^2 = 11.006916$, and the $\epsilon$-Pareto curve saturates `Thm P1-W5.1` to `1e-6` (`eps=0.005: 10.482432`, `0.002: 10.790948`, `0.001: 10.897862`).

### 2.2 `Thm P1-W5.5` — Universal-$\epsilon$ Odd-Cycle `G3` Impossibility & Partial-NE Waterbed Conservation Law
1. **Universal-$\epsilon$ Odd-Cycle Impossibility:** For **every** universal cap $\epsilon > 0$, $\mathrm{Las}_2^{+,\epsilon}(C_5) = \max\!\big(2,\, \sqrt{5}/(1 + \epsilon(\sqrt{5}-1))\big) < \sqrt{5} = \Theta(C_5)$ (verified exact across $\epsilon \in \{0.25, 0.15, 0.10, 0.05, 0.02, 0.01\}$: e.g. $\epsilon = 0.05 \Rightarrow 2.105915$, $\epsilon = 0.01 \Rightarrow 2.208766 < 2.236068$), automatically violating `G3` on $C_5 \boxtimes C_5$; likewise `Las_2^{+, k_ne=1}(C_5^3) = 10.618655 < 5^{3/2} = 11.180340$ (independently confirming Plane 4's `10.617626`, `Thm P4-W5.2`). Setting $\epsilon = 0$ restores $C_5 = \sqrt{5}$ but collapses every graph $G$ to $\vartheta'(G)$ (`0%` gain on $C_7^{\boxtimes d}$).
2. **Partial / Asymmetric Non-Edge Waterbed Conservation Law:** For any non-edge partition $\overline{E}(G) = S \sqcup T$ with $Z^{(1,1)}_{xy} \le 0$ on $S$, `Thm P1-W5.1` forces the conserved Schrijver-weighted leakage onto the complementary shell $T$: $\sum_{v \in T} \frac{Z^{(1,1)}_{0,v}}{\gamma} y_{\mathrm{Sch}}(v) \ge \frac{\vartheta'(G) - c_0}{c_0}$.
   - **Cross-Plane Unification with Plane 4 `Thm P4-W5.3` (`#72`):** On **full `Las_2^+`($C_7^2$)**, squeezing either shell doubles positive leakage on the complementary shell (`NE_1<=0` alone $\Rightarrow c_0 = 10.009128 < \sqrt{108}$, matching Plane 4's `10.009143` to `1.5e-5`!), leaving massive cross-edge Kronecker violations on `witness_k4_108.json` (`1,888/5,778 = 32.7%` cross-edge pairs, `64.9%` cross-factor, `77.0%` `k_ne>=2`). On **pure `k_ne=1` `Las_2^+`**, Plane 4 (`#72`) showed `NE_1<=0` collapses `100%` to $\vartheta$ — an exact corollary of the waterbed law because no `NE_2` pair rows exist to absorb the displaced positive mass!

| $C_7^{\boxtimes 2}$ Partial-NE Mode (`Full_Las2_plus`) | $c_0(C_7^2)$ | $c_0^2$ vs $108$ | $\sum_+ \mathrm{NE}_1/\gamma$ | $\sum_+ \mathrm{NE}_2/\gamma$ | Tot Leak/$\gamma$ | `w108` `EDGE*NE` Viol | `rak5` `G3` |
|---|---:|---:|---:|---:|---:|---:|---|
| Unconstrained | `10.008606` | `100.1722` | `2.8030` | `1.8577` | `1.2457` | `+3575.27` | FAIL (`<sqrt(108)`) |
| `NE_1 <= 0` ONLY (`24` pairs capped) | `10.009128` | `100.1826` | `0.0000` | **`3.7508`** (2.02x!) | `1.2518` | `+152.75` | FAIL (`<sqrt(108)`) |
| `NE_2 <= 0` ONLY (`16` pairs capped) | `10.009043` | `100.1809` | **`4.8220`** (1.72x!) | `0.0000` | `1.5812` | `+535.53` | FAIL (`<sqrt(108)`) |
| `Both <= 0.005` | `10.482432` | `109.8814` | `0.1200` | `0.0800` | `0.0500` | `+8.20` | FAIL (`C_7^4=118.24`) |
| `Both <= 0.0` (`Thm P1-W5.1` collapse) | `11.006916` | `121.1522` | `0.0000` | `0.0000` | `0.0000` | `0.00` | PASS (`0%` gain) |

---

## 3. `P1-H2.v5` Part B — Lovász Optimal Face & `Z_Gal` vs `Active_A` Synthesis (`Thm P1-W5.4`)

Ingesting Plane 2's full `35/35` unrestricted $C_7^{\boxtimes 4}$ dual ([p2_w5_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane2/p2_w5_phaseA_handoff.json): certified sandwich `[116.143801, 118.265700]`, `poly_alpha_ub = 118.243284` $\Rightarrow \alpha(C_7^{\boxtimes 4}) \le 118$) reveals a sharp structural split:
- **Lovász Primal Support** ($\chi \in \{0, \pm 3\}^4$, `5` orbits / `81` chars): carries only **`3.80%`** of dual trace (`1.15%` DC + `2.65%` pure-$Z_{\mathrm{Gal}}$), yet `63.31%` of Frob².
- **Lovász Zero-Set** ($\exists j: \chi_j \in \{\pm 1, \pm 2\}$, `30` orbits / `2,320` chars): carries **`96.20%`** of all dual trace = **`37.43%` `Active_A4` ($n_3 = 0$)** + **`58.77%` mixed `Z_Gal` ($n_3 \ge 1$)**! By $n_3$: `n_3=0: 38.58%`, `n_3=1: 39.03%`, `n_3=2: 18.28%`, `n_3=3: 3.81%`, `n_3=4: 0.30%` (top 4 orbits: `[0,1,2,3]` `7.96%`, `[1,1,2,3]` `7.17%`, `[0,1,1,2]` `6.33%`, `[1,2,2,3]` `6.04%`).

> **Theorem (`Thm P1-W5.4`, Lovász Optimal-Face Dimension Law & Superadditive `Active_A`–`Z_Gal` Synergy).**
> 1. **Exact Dimension Law:** On $C_p^{\boxtimes d}$ ($p \in \{5, 7\}$, $m = (p-1)/2$), complementary slackness against $\widehat{D_{\mathrm{Lov}}^{(d)}} > 0$ on `Active_A` ($n_m = 0$) plus the $d+1$ vertex/edge equations pin `DC` and the $d$ pure-$\{0, m\}$ `Z_Gal` modes, leaving the affine dimension of the $B_d$-symmetric Lovász optimal face $\mathcal{F}_{\mathrm{Lov}}^{B_d}(C_p^{\boxtimes d})$ **identically equal to the count of mixed `Z_Gal` orbits**:
>    $$\dim\!\big(\mathcal{F}_{\mathrm{Lov}}^{B_d}(C_7^{\boxtimes d})\big) = \frac{d(d-1)(d+4)}{6} \in \{0, 2, 7, 16, 30\}, \qquad \dim\!\big(\mathcal{F}_{\mathrm{Lov}}^{B_d}(C_5^{\boxtimes d})\big) = \binom{d}{2} \in \{0, 1, 3, 6, 10\} \quad (d=1..5).$$
> 2. **Exact Axis-Vanishing Cliff at $d = 4$:** Inside $\mathcal{F}_{\mathrm{Lov}}^{B_d}(C_7^{\boxtimes d})$, $\min y_2(\mathrm{axis})$ drops $1.1588 \to 0.286208$ ($d=2$) $\to 0.034049$ ($d=3$) $\to \mathbf{0.000000}$ ($d=4, 5$; already $0$ at $d \ge 2$ on $C_5^{\boxtimes d}$). Consequently, axis-truncated `Las_2^+` drops strictly on $C_7^1$ (`3.0000`), $C_7^2$ (`10.4834`), $C_7^3$ (`36.3862`), then **collapses identically to $\vartheta_7^4 = 121.152193$ (`0.0%` gain) on $C_7^4$ even with ALL `35/35` orbits**! Meanwhile full `k_ne=1` retains strictly positive minimum mass (`1.0724` $\to$ `0.6419` $\to$ `0.3291` $\to$ `0.1644` for $d=2..5$).
> 3. **Quotient vs Unrestricted Reconciliation & Superadditive Cross-Sector Synergy:**
>    - On **unrestricted $C_7^{\boxtimes d}$ under pure `k_ne=1`**, pair coverage shrinks $100\% \to 60.0\% \to 34.2\% \to 18.6\% \to 9.8\%$ while $\dim(\mathcal{F}_{\mathrm{Lov}}^{B_d})$ explodes $0 \to 2 \to 7 \to 16 \to 30$. Consequently `Active_A` alone decays $100\% \to 94.7\% \to 44.8\% \to \mathbf{0.0\%}$ (`121.152` on $C_7^4$!). On $C_7^3$ `k_ne=1` (`K=54`, unitary Parseval-ADMM `parseval_err=1.12e-16`), `ALL` certifies **`34.5084`** (`primal=34.5162`, `-2.009` drop; dual trace `Active_A3: 46.87%`, `Z_Gal: 52.59%`), `Active_A3 + n_3=1` recovers **`91.74%`** (`34.6744`), while solo `Active_A3` (`35.6182`, `44.8%` cert / `49.3%` primal) and solo `Z_Gal` (`primal=35.7780` [`36.9%`], cert UB `37.4882` $\to 0\%$ solo cert) sum to `< 100%` — proving **strict superadditive synergy**: `Active_A` locks the Lovász zero-set first row while mixed `Z_Gal` ($n_3 = 1, 2$) kills the $\frac{d(d-1)(d+4)}{6}$-dimensional $\mathcal{F}_{\mathrm{Lov}}$ freedom!
>    - On **quotients $Q_{343}^{(1),(2)}$** ($H = \langle(1,1,2,3)\rangle, \langle(1,1,2,2)\rangle$), coset folding ($\min_k k_{\mathrm{ne}}(v + kg) = 1$) inflates `k_ne=1` pair coverage to **`94.7%` (`124/131`) and `86.5%` (`115/133`)** — restoring the dense-pair regime of $C_7^2$ (`60%`) and full-pair $C_7^4$ (`100%`, where Wave 4 `Active_A4` gave `119.94`), cleanly explaining why `Active_A4` carries `96.9–98.8%` (`15.8826`) on $Q_{343}^{(2)}$ yet collapses to `0%` on sparse (`18.6%`) unrestricted $C_7^4$!

| Graph & Pair Shell | Pair Frac | $\dim \mathcal{F}_{\mathrm{Lov}}$ | $\vartheta_p^d$ | `ALL` | `Active_A` Only (% drop) | `Z_Gal` Only (% drop) | `n_3 <= 1` (% drop) | Dual Trace (`Act` / `Z_Gal`) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $C_7^1$ full (Clarabel) | `100.0%` | `0` | `3.317667` | `3.000000` | `3.000000` (`100.0%`) | `3.000000` (`100.0%`) | `3.000000` (`100%`) | `0.0% / 0.0%` (`DC=100%`) |
| $C_7^2$ full (Clarabel) | `100.0%` | `2` | `11.006916` | `10.008997` | `10.020149` (`98.9%`) | `10.074425` (`93.4%`) | `10.009568` (`99.9%`) | `60.2% / 38.7%` |
| $C_7^2$ `k_ne=1` (Clarabel) | `60.0%` | `2` | `11.006916` | `10.062172` | `10.112261` (`94.7%`) | `10.366733` (`67.8%`) | `10.064266` (`99.8%`) | `57.2% / 41.3%` |
| $C_7^2$ `axis` (Clarabel) | `20.0%` | `2` | `11.006916` | `10.483415` | `10.822968` (`35.1%`) | **`11.006916` (`0.0%`)** | `10.483966` (`99.9%`) | `71.1% / 28.0%` |
| $C_5^3$ `k_ne=1` (Clarabel) | `55.1%` | `3` | `11.180340` | `10.618655` | `10.940789` (`42.6%`) | `10.985223` (`34.7%`) | `10.667320` (`91.3%`) | `45.0% / 53.4%` |
| $C_7^3$ `axis` (Clarabel) | `3.8%` | `7` | `36.517283` | `36.386221` | `36.416881` (`76.6%`) | **`36.517283` (`0.0%`)** | `36.414245` (`78.6%`) | `88.6% / 11.2%` |
| $C_7^3$ `k_ne=1` (ADMM cert) | `34.2%` | `7` | `36.517283` | **`34.508431`** | `35.618198` (`44.8%`) | `36.517283`* (`36.9%` p) | **`34.674443` (`91.7%`)** | **`46.9% / 52.6%`** |
| $C_7^4$ `axis` (Clarabel) | `0.7%` | `16` | `121.152193` | **`121.152193`** | **`121.152193` (`0.0%`)** | **`121.152193` (`0.0%`)** | **`121.152191` (`0.0%`)** | collapsed (`min_axis=0`) |
| $C_7^4$ `k_ne=1` (Plane 2 `#68`) | `18.6%` | `16` | `121.152193` | **`118.243284`** | **`121.151726` (`0.0%`)** | *(needs `Act`+`Z_Gal`)* | `n_3<=2`: `95.9%` tr | **`37.4% / 61.4%`** |
| $Q_{343}^{(2)}$ `k_ne=1` (W4) | **`86.5%`** | `88` | `17.307456` | `15.8826` | `15.8826` (`96.9–98.8%`) | — | — | `Active_A4` dominant |

*\*On $C_7^3$ `k_ne=1` `Z_Gal`-only, raw primal is `35.778019` (`36.9%` of drop), while raw ADMM box UB had residual `dual_pos_excess = 1.803` (`37.4882`), capped by embedded `Las_1` at $\vartheta_7^3 = 36.517283$.*

---

## 4. `P1-H1.v5` — Analytic $\beta = c_0$ Linear Closure & Quadratic/Anisotropic Dual Hierarchy (`Thm P1-W5.2`, `Thm P1-W5.3`, `Thm P1-W5.6`)

1. **Phase A Analytic Foundation (`Thm P1-W5.2` & `Thm P1-W5.3` + `#65` Polish Fixes):**
   - Exact Parseval variance $\mathrm{Var}_{\chi \neq 0}(\mu) = s_2(U) - D_{c_0}^2/N_U < 1$ holds on **10/10** codes (`n = 8..16`, including exact MITM `HD_16_4`: `var = 0.8235 < 0.9005`, `min(3*e_j) = +0.1041`), with exact variance-threshold rate $\kappa_{\mathrm{var}}(c_0) = \log_7(1 + 2c_0^2) = \mathbf{0.246633888095595}$ (`0.246634`, correcting the 1-digit text typo `0.246616` in `#64`).
   - `Thm P1-W5.3`: Single-coordinate Lee-1 spikes $\mu(e_j) \ge 0.80194\,\mu_0$ attain the global `max_nd` on `8/9` full-FFT codes (`0.809*\mu_0` on `HD_16_4`), forcing all unshifted and midpoint-shifted `2q = 4` (`-16.95..-666.95`) and `2q = 12` (`-0.40..-27.90`) moment bounds strictly negative on `9/9` codes.
   - `#65` full-precision multi-shell `k_ne >= 2` audit (`ZERO k_ne=1`, `8/8` `rak5`-verified): retaining full float precision in `diag_shift_c0_rate_full_prec` eliminates the `-1.84e-7` rounding artifact completely (`Sat_U8_2: +8.53e-6`, `Sat_n12_m3_2: +2.3e-8`, `Sat_n12_m3_4: +9.2e-8`, all `8/8` strictly `>= 0`).
2. **Phase B Breakthrough — `Thm P1-W5.6` (Analytic Derivative Lift, Radial Lock, & Coordinate-Anisotropic `PairQuad` $\beta = c_0$ Edge-Only Hierarchy):**
   - Differentiating $F(\chi; t) = \prod_j (1 + 2t \cos(2\pi \chi_j/7))$ at $t = c_0$ gives exact identity $\widehat{\mathrm{wt}\cdot c_0^{\mathrm{wt}}}(\chi) = -\prod_{j \neq k} \widehat{d_1}(\chi_j) < 0$ on **every** $n_3(\chi)=1$ `Z_Gal` character (lifting `3*e_k` directly off zero when weighted negatively!) and $\widehat{\binom{\mathrm{wt}}{2} c_0^{\mathrm{wt}}}(\chi) > 0$ on every $n_3(\chi)=2$ character.
   - Testing 6 nested **pure edge-only** (`d(non-edge) == 0`, certifying Lovász $\vartheta(U)$ directly via independent Radix-7 FFT!) subspaces across all **9** $n = 8..14$ codes exposes two sharp laws:
     - **Radial Lock vs Anisotropic Breakthrough:** 2-parameter `deg1(wt)` amplifies sub-$\vartheta_7$ gains **`1.5x–18x`** on `5/5` $\kappa \ge 0.30$ codes. Yet on `AF_11_3` ($\kappa = 0.273 < 1/3$), even **all-degree `FullRad`** remains `100%` locked at `3.317667`, whereas coordinate-anisotropic `LinCoord` (`O(n)`) and `PairQuad` (`O(n^2)`) smash straight through to **`3.314257`** — beating even Phase A's non-edge `k_ne >= 2` Schrijver LP (`3.315510`) with **ZERO non-edges**! Indeed, pure edge-only `PairQuad` beats Phase A's `k_ne >= 2` LP on **5/5** non-saturated codes (`AF_14_5` plunges to **`3.097262`**, breaking `3.10`!).
     - **Lovász-Saturation Dichotomy:** All **3/3** Lovász-saturated $\kappa = 0.25$ codes (`Sat_U8_2`, `Sat_n12_m3_2`, `Sat_n12_m3_4`) stay `100%` locked at `3.317667` even under `PairQuad`, proving cleanly that saturated $\kappa = 0.25$ codes strictly require leaving edge-only Lovász ($\vartheta$) for Schrijver `k_ne >= 2` non-edge perturbations ($\vartheta'$), whereas non-saturated codes ($\kappa \ge 0.273$) already contract strictly inside $O(n^2)$ pure edge-only quadratic $\beta = c_0$ templates.

| Code ($\kappa$) | `deg0(c_0)` | `deg1(wt)` | `deg2(qwt)` | `FullRad` | `LinCoord` $O(n)$ | **`PairQuad` $O(n^2)$** | Phase A `k_ne>=2` LP | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `Sat_U8_2` (`0.250`) | `3.317667` | `3.317667` | `3.317667` | `3.317667` | `3.317667` | `3.317667` (`37`p) | `3.317659` | Saturated (needs `k_ne>=2`) |
| `Sat_n12_m3_2` (`0.250`) | `3.317667` | `3.317667` | `3.317667` | `3.317667` | `3.317667` | `3.317667` (`79`p) | `3.317667` | Saturated (needs `k_ne>=2`) |
| `Sat_n12_m3_4` (`0.250`) | `3.317667` | `3.317667` | `3.317667` | `3.317667` | `3.317667` | `3.317667` (`79`p) | `3.317667` | Saturated (needs `k_ne>=2`) |
| `AF_11_3` (`0.273`) | `3.317667` | `3.317667` | `3.317667` | **`3.317667`** | `3.317525` | **`3.314257`** (`67`p) | `3.315510` | **Radial Lock broken by Aniso!** |
| `AF_10_3` (`0.300`) | `3.317380` | `3.312515` | `3.311990` | `3.310094` | `3.296230` | **`3.271981`** (`56`p) | `3.289873` | **Beats MS LP (`-0.0179`)** |
| `HD_13_4` (`0.308`) | `3.249423` | `3.239467` | `3.239059` | `3.235682` | `3.229739` | **`3.212728`** (`92`p) | `3.229913` | **Beats MS LP (`-0.0172`)** |
| `AF_12_4` (`0.333`) | `3.281073` | `3.249333` | `3.247424` | `3.240129` | `3.237377` | **`3.208359`** (`79`p) | `3.242054` | **Beats MS LP (`-0.0337`)** |
| `HD_12_4` (`0.333`) | `3.214499` | `3.168102` | `3.165139` | `3.155651` | `3.159974` | **`3.123311`** (`79`p) | `n/a` | **`-0.1944` below $\vartheta_7$!** |
| `AF_14_5` (`0.357`) | `3.164019` | `3.157846` | `3.151094` | `3.145025` | `3.140674` | **`3.097262`** (`106`p) | `3.138556` | **Beats MS LP (`-0.0413`, `<3.10`!)** |

---

## 5. Honest Autopsies, Proposed Wave 5 Master Seals, & Wave 6 Directions

### Honest Autopsies
1. **Why `Las_r^+` Cannot Lift to $\Theta(C_7)$ via `G3`:** `Thm P1-W5.1` (all-graph Schrijver) + `Thm P1-W5.5` (universal-$\epsilon$ $C_5$ impossibility + partial-NE waterbed law) + Plane 4 `Thm P4-W5.2/W5.3` close the entire Lasserre-to-`G3` direct lifting route. Any sub-$\vartheta(C_7)$ upper bound on $\Theta(C_7)$ MUST abandon `Las_r^+` product lifting and instead use genuinely **multiplicative** graph parameters (e.g., Haemers / spectral-rank / Strassen asymptotic spectrum duals that satisfy $G_1, G_2, G_3$ structurally!).
2. **`C_7^3` `k_ne=1` `Z_Gal`-Only ADMM Dual Excess:** While `ALL` (`34.5084`, excess `0.031`), `n_3<=1` (`34.6744`, excess `0.049`), and `Active_A3`-only (`35.6182`, excess `0.177`) converged tightly, `Z_Gal`-only (`11/20`) had slow dual convergence (`primal=35.7780`, `dual_r0=35.6852`, `dual_pos_excess=1.803`), so its solo certified box UB (`37.4882`) was capped by embedded `Las_1` at $\vartheta_7^3 = 36.5173$. Both its raw primal (`36.9%` drop vs `49.3%` for `Active_A3`) and certified dual confirm strict superadditivity (`49.3% + 36.9% = 86.2% < 100%`).
3. **Asymptotic High-$d^*$ Linear Closure Remains Unproved for $\kappa \in (0, \kappa_{\mathrm{var}}]$:** `PairQuad` ($O(n^2)$ edge-only) unlocks huge finite-$n$ gains on all non-saturated codes (`kappa >= 0.273`), and `Thm P1-W5.2` explains variance contraction for $\kappa > 0.246634$, but proving an analytic asymptotic gap $\Theta_{\mathrm{lin}}(C_7) < \vartheta_7$ uniformly across ALL saturated $\kappa = 0.25$ codes still requires analytic `k_ne >= 2` non-edge Schrijver perturbations (`MS-W3-1`) rather than edge-only Lovász duals.

### Proposed Wave 5 Master Seals (Plane 1)
1. **`MS-W5-P1-1` (All-Graph Schrijver Non-Edge Leakage & Partial-NE Waterbed Seal — `Thm P1-W5.1` + `Thm P1-W5.5`):** Permanently retire ALL attempts to make level-$r$ ($r \ge 2$) Lasserre / SOS duals satisfy `G3` via uniform non-edge caps ($\epsilon > 0$ fails $C_5 < \sqrt{5}$; $\epsilon = 0$ collapses to $\vartheta'(G)$) OR partial/shell-selective non-edge caps (`NE_1 <= 0` / `NE_2 <= 0` waterbed conservation).
2. **`MS-W5-P1-2` (`F_Lov` Mixed-`Z_Gal` & Axis-Collapse Seal — `Thm P1-W5.4`):** Permanently retire axis-only `Las_2^+` on $C_7^{\boxtimes d}$ ($d \ge 4$, exact collapse to $\vartheta_7^d$) AND retire standalone `Active_A`-only (`n_3 = 0`) pure `k_ne=1` runs on unrestricted $C_7^{\boxtimes d}$ ($d \ge 4$, exact `0%` collapse); require BOTH `Active_A` + mixed `Z_Gal` ($n_3 = 1, 2$) for all $d \ge 4$ sparse `k_ne=1` engines.
3. **`MS-W5-P1-3` (Linear-Code Lee-1 Moment & Radial-Lock Seal — `Thm P1-W5.3` + `Thm P1-W5.6`):** Retire univariate polynomial moments $\mathrm{Tr}(P(A_U^{(c_0)}))$ on $\beta = c_0$ (blocked by $\mu(e_j) \ge 0.80194\,\mu_0$) and isotropic radial weight-polynomials below $\kappa = 0.30$ (`AF_11_3` Radial Lock); require coordinate-anisotropic `PairQuad` ($O(n^2)$) for non-saturated codes and Schrijver `k_ne >= 2` non-edges for Lovász-saturated $\kappa = 0.25$ codes.

### Wave 6 Directions
1. **For `P1-H2` (Beyond Lasserre to True `G3`):** Pivot completely from Lasserre `G3` lifting to **explicitly submultiplicative algebraic invariants** (Schrijver–Haemers generalized minrank / asymptotic spectrum functionals over $\mathbb{F}_q$ or $\mathbb{C}$ calibrated directly against `C_5 = sqrt(5)` and `C_7 * C_7^c >= 7`!).
2. **For `P1-H1` (Closed-Form Analytic `PairQuad` + `k_ne >= 2`):** Derive an explicit code-adaptive formula for the $O(n^2)$ `PairQuad` coefficients $q_{ij}$ from the parity-check matrix $H$ (using pair-column inner products in $U^\perp$) to turn `PairQuad` into an analytic zero-LP theorem on all non-saturated $\kappa \ge 0.273$ codes, and test hybrid `PairQuad` + `k_ne >= 2` on `n = 16, m = 4` (`HD_16_4`) via MITM!
