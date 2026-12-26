# Move 71 Proof Note — Dual-Track `P3` Deep Audit (Conflict-1 LNS Tunneling, Non-DC Covariance & Exact `m_4 / d_H(-j) / s_x` Anatomy)

_Date: 2026-12-25 · Campaign: `move71-p3-lns-ming-tunneling-nondc-cov-and-m4-anatomy` · Remote: `wick` 32c CPU (`15.11 s` total, `WICK_CLEAN`) · Local independent verifier: `PASS 32/32` (`AST = 14,106` nodes / `0` violations)._

## 0. Headline Findings & Move 70 Confound Corrections

1. **CRITICAL CONFOUND CORRECTED (`Gamma_{ij}` → Unconfounded `Gamma_{ij}^{nonDC}`):**
   Move 70 reported positive off-diagonal $\Gamma_{ij} \in [+0.029, +0.051]$ growing coherently with $n$. Exact DC-vs-non-DC decomposition shows **`85.2%–102.1%`** of $\Gamma_{ij}$ is the trivial DC-split term $p_0(1-p_0)(h(0)-\mu^{\mathrm{nd}})^2$ (`93.8%` on $C_7^5\ I_{367}$). After conditioning on $\xi \neq \mathbf{0}$, the **true non-DC correlation** $r_{\mathrm{nonDC}}$ is modest and signed by code structure: **`+0.032 to +0.088`** on $C_7^{4..7}$ champions (`+0.052` `W55555`, `+0.157` $I_{10}$), **`-0.022`** on $I_{33}$, **`-0.037`** on the product control $I_{10} \times I_{33}$, and **`0.000`** on $C_5^5$ defect.
2. **Conflict-1 Ejection LNS Tunneling (`71-A`, `0` Counterexamples `< 0.05`):**
   Adding $O(1)$ `blocker_xor[v]` ejection hit `C_5^4` `G = 0.00e+00` (`31/32` threads in `0.18 s`, `813K` ejections) and yielded:
   - **New $C_7^4\ M=108$ IS (`ov = 0.991` vs `d4_M108`):** `G = 0.074035` (`P_1 = 0.9313`, down `-0.00185` from `I_108`'s `0.075888`).
   - **Full basin tunneling on $C_7^4$ (`M = 100, 96`, `ov = 0.020, 0.041`, `32/32`):** `G = 0.08489` and `0.08011` (`P_1 = 0.9145–0.9168`, strictly higher than `I_108`).
   - **Partial basin tunneling on $C_7^5$ (`M = 363`, `ov = 0.700`):** `G = 0.07232–0.07254` (`P_1 = 0.9348–0.9349`, strictly higher than `I_367`'s `0.06706`).
3. **Exact `m_4`, `d_H(-j)` Locality & `s_x > h(0)` Tail Anatomy (`71-B`, `1.72 s` Through $C_7^{10}\ I_{134705}$):**
   - **Sharp `d_H(-j)` localization (even at $d = 10$!):** On $C_7^{10}\ I_{134705}$, **`99.5%`** of $u_I^* M^{(j)} u_I - k_3(0)$ comes from $d_H(-j) \le 4$ (`c = [0.0070, 0.1024, 0.1932, 0.0400, 0.0211]`), peaking at **`d_H(-j) = 2` (`53%` alone!)**. On $C_7^8\ I_{12143}$, `82%` lives at $d_H(-j) \le 2$.
   - **Strong row-sum inhomogeneity vs `r_1*` / `KF_chiral` / $H^\perp$:** `C_5^4 KF_chiral` and $H^\perp$ have `0.0%` of vertex-axis rows above $h(0)=0.9479$ (`s_x` constant), whereas **`10.2%–18.9%`** of ALL vertex-axis rows on $C_7^{5..10}$ strictly exceed $h(0)$ (`s_x in [0.438, 1.259]`)!
   - **Degree-4 slacks $E[p_4(M)], E[q_4(M)]$ are `2×–2.7×` larger than `r_1*`:** `r_1*` circulant has `m_4 = 0.28175, E[p_4] = 0.01625, E[q_4] = 0.01462` (`1D {0,2,4}: 0.28608, 0.01370, 0.00679`), while $C_7^{5..10}$ champions stabilize at **`m_4 = 0.146–0.162, E[p_4] = 0.030–0.033, E[q_4] = 0.037–0.039`**.

---

## 1. Broken Closed Buckets & Assumptions (`AGENTS.md` Rule 2)

- **Self-Correction on Move 70's $\Gamma_{ij}$:** Strips the trivial $p_0(1-p_0)$ DC-vs-bulk split (`85%–102%` of $\Gamma_{ij}$) to measure the genuine non-DC bulk correlation $r_{\mathrm{nonDC}}$.
- **Breaks `B03/B38/B39` & degree-$\le 2$ `r_1^{\otimes n}` mimicry (`Thm P3-0`):** Quantifies exact degree-4 moments ($m_4, \Delta_4, E[p_4], E[q_4]$), exact $d_H(-j)$ locality of the $P_3$-cylinder edges, and row-sum exceedance $P(s_x > h(0)) > 0$.

---

## 2. Track 1 (`71-A`) — Non-DC Conditional Covariance Table

| Set | $p_0$ | $G$ | $\mu^{\mathrm{nd}}$ | `full_off` | `dc_off` (`%`) | `nd_diag` | `nd_off` | $r_{\mathrm{nonDC}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $C_5^5$ defect | `0.8944` | `0.00944` | `+0.8050` | `0.00000` | `0.00000` (`0%`) | `0.00000` | `0.00000` | **`0.0000`** |
| $C_7^2\ I_{10}$ | `0.9085` | `0.06258` | `+0.2639` | `+0.04487` | `+0.03866` (`86.2%`) | `0.43244` | `+0.06786` | **`+0.1569`** |
| $C_7^3\ I_{33}$ | `0.9037` | `0.07273` | `+0.1928` | `+0.04861` | `+0.04963` (`102.1%`) | `0.49463` | `-0.01065` | **`-0.0215`** |
| $C_7^4\ I_{108}$ | `0.8914` | `0.07589` | `+0.2489` | `+0.05137` | `+0.04701` (`91.5%`) | `0.45766` | `+0.04010` | **`+0.0876`** |
| $C_7^5\ I_{367}$ | `0.9131` | `0.06706` | `+0.1765` | `+0.05036` | `+0.04723` (`93.8%`) | `0.48806` | `+0.03595` | **`+0.0737`** |
| $C_7^5\ \mathrm{W55555}$ | `0.9131` | `0.06840` | `+0.1611` | `+0.05131` | `+0.04911` (`95.7%`) | `0.48997` | `+0.02530` | **`+0.0516`** |
| $C_7^5\ I_{10}\times I_{33}$ | `0.8210` | `0.06867` | `+0.5642` | `+0.01907` | `+0.02159` (`113.2%`) | `0.38019` | `-0.01409` | **`-0.0371`** |
| $C_7^6\ I_{1120}$ | `0.8399` | `0.09368` | `+0.3628` | `+0.04831` | `+0.04603` (`95.3%`) | `0.44114` | `+0.01423` | **`+0.0323`** |
| $C_7^7\ I_{3686}$ | `0.8332` | `0.07079` | `+0.5236` | `+0.02938` | `+0.02502` (`85.2%`) | `0.40156` | `+0.02615` | **`+0.0651`** |
| `tun_C7^4_M96` | `0.8089` | `0.08011` | `+0.5287` | `+0.02990` | `+0.02714` (`90.8%`) | `0.33170` | `+0.01447` | **`+0.0436`** |
| `tun_C7^5_M340` | `0.9031` | `0.07238` | `+0.2008` | `+0.05207` | `+0.04881` (`93.8%`) | `0.48599` | `+0.03359` | **`+0.0691`** |

---

## 3. Track 2 (`71-B`) — Exact `m_4`, `p_4/q_4` Slacks & Row-Sum Tail

| Dataset | $G$ | $V_2$ | $\Delta_3$ | $\Delta_4$ | $m_4$ | $E[p_4]$ | $E[q_4]$ | `P(s_x > h(0))` | $s_x$ `[min, max]` | `effrk` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `r_1*` circulant | `0.43307` | `0.13587` | `-0.01626` | `0.02888` | `0.28175` | `+0.01625` | `+0.01462` | `0.000` | — | — |
| `1D {0,2,4}` | `0.08144` | `0.14614` | `-0.02361` | `0.03203` | `0.28608` | `+0.01370` | `+0.00679` | — | — | — |
| $C_5^4\ \mathrm{KF}_{\mathrm{chiral}}$ | `0.00000` | `0.02493` | `0.00000` | `0.00102` | `0.23915` | `+0.02264` | `+0.01615` | `0.000` | `[0.894, 0.894]` | `0.9438` |
| $C_7^3\ H^\perp$ | `0.29193` | `0.13191` | `+0.00598` | `0.03087` | `0.32323` | `+0.02361` | `+0.02965` | `0.000` | `[0.656, 0.656]` | `0.6677` |
| `RAND_C7^5` | `0.45454` | `0.13738` | `+0.04979` | `0.06419` | `0.45546` | `+0.06170` | `+0.03128` | `0.104` | `[-0.762, 1.963]` | `0.6586` |
| $C_7^5\ I_{367}$ | `0.06706` | `0.05042` | `-0.00348` | `0.00509` | `0.14837` | `+0.03209` | `+0.03935` | **`0.102`** | `[0.482, 1.135]` | `0.8402` |
| $C_7^5\ \mathrm{W55555}$ | `0.06840` | `0.05052` | `-0.00350` | `0.00512` | `0.14852` | `+0.03207` | `+0.03932` | **`0.102`** | `[0.438, 1.086]` | `0.8399` |
| $C_7^6\ I_{1120}$ | `0.09368` | `0.04848` | `-0.00328` | `0.00498` | `0.14558` | `+0.03287` | `+0.03941` | **`0.121`** | `[0.488, 1.195]` | `0.8454` |
| $C_7^7\ I_{3686}$ | `0.07079` | `0.05772` | `-0.00450` | `0.00684` | `0.15964` | `+0.03046` | `+0.03758` | **`0.189`** | `[0.572, 1.259]` | `0.8212` |
| $C_7^8\ I_{12143}$ | `0.07022` | `0.05930` | `-0.00460` | `0.00703` | `0.16213` | `+0.02994` | `+0.03748` | **`0.164`** | `[0.545, 1.154]` | `0.8172` |
| **$C_7^{10}\ I_{134705}$** | **`0.06756`** | **`0.04977`** | **`-0.00341`** | **`0.00499`** | **`0.14737`** | **`+0.03229`** | **`+0.03943`** | **`0.102`** | `[0.482, 1.135]` | `0.8419` |
| `chiral_d7` | `0.14536` | `0.04293` | `-0.00427` | `0.00602` | `0.13577` | `+0.03618` | `+0.03701` | `0.157` | `[0.566, 1.192]` | `0.8606` |
| `chiral_d10` | `0.23892` | `0.02494` | `-0.00130` | `0.00216` | `0.10940` | `+0.04070` | `+0.04128` | `0.039` | `[0.427, 1.157]` | `0.9140` |

## 4. Next Move (`Move 72` — Attack the Real `d_H(-j) <= 2` Bottleneck!)

Because **`82%–99.5%`** of $u_I^* M^{(j)} u_I - k_3(0)$ is concentrated on **$d_H(-j) \le 4$** (peaking sharply at **`d_H(-j) = 2`**, NOT `d_H(-j) = 0` as in `r_1*`!), the next analytical target is completely concrete:
- **Test the `d_H(-j) <= 2` Local Cylinder Packing Bound:** On `P_3^2 × C_7` (only `9 × 7 = 63` vertices!), derive the exact finite-volume LP/combinatorial ceiling on the pair counts $(E_2^{(0)}, E_2^{(1)}, E_2^{(2)}, E_3^{(1)}, E_3^{(2)})$ compatible with **local independent sets in $C_7^{\boxtimes 3}$** (`|I cap B| <= alpha(B)`). Since `r_1*` puts *all* its mass at $d_H(-j) = 0$ (`E_2^{(0)} = 1.604`), forcing $E_2^{(0)} \ll 1.604$ directly converts into a **universal $G(I_n) \ge c > 0$ binary floor**!
