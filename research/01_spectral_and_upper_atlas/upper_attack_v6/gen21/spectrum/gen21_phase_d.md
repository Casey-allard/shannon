# Generation 21 Phase D — Track Spectrum: Audit Closure (`S21-1`), Universal $P_3^d$ Local-Filter Ceiling, First-Ever Strict `Las_3^+(C_7^{\boxtimes 2}) < Las_2^+(C_7^{\boxtimes 2})`, & Parity-Hyperplane `Las_2^+` Amplification

**Status:** All Gen 21 Phase A audit findings (`#356` PASS, minor polish `S21-1`), Cross-Pollination Clusters 1 & 3 (`#353`: Wild `W29.1`/`W29.5`, Wild2 `W2-1(b)`/`W2-2(b)`/`W2-3(a)`, Fourier `G68`), and Oracle Phase B deliverables (`G21-S1(1)`, `G21-S1(2)`, `G21-S2` `#361`) resolved and verified by standalone [`verify_gen21_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/spectrum/verify_gen21_phase_d.py) (**`2.42s`**, 1T, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/redteam/other-track imports).

---

## 1. Audit Closure (`#356`): `S21-1` Patch

- **`S21-1` (`gen21_spectrum_report.md` L56):** Patched [`gen21_spectrum_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/spectrum/gen21_spectrum_report.md#L56) to explicitly distinguish the *pairwise-product Lovász extension* $y_S^{\mathrm{prod}} = r_7^{3|S|}\prod_{\{u,v\}\subseteq S}(1 - a_3(u,v))$ (and its inclusion-exclusion pseudo-distribution $p_{\mathrm{Lov}}^{\mathrm{prod}}$) from arbitrary feasible higher-order Lovász/Schrijver moment completions for $|S| \ge 3$. `Thm S70(b)` below directly tests **all** feasible joint completions $p \in \Delta(\mathcal{I}(P_3^d))$ simultaneously against $\vartheta'(C_7^{\boxtimes d})$ and gates the result on `G1` ($C_5^{\boxtimes 2m}$), `G2` ($C_7 \boxtimes C_7^c$), and `G3` ($\boxtimes$-submultiplicativity).

---

## 2. `Thm S70(a)–(c)` — Cluster 1 Resolution: Tri-Root Linear-SOS Violation on $y_S^{\mathrm{prod}}$, Universal Translation-Invariant $P_3^d$ Local-Filter Ceiling, & Reconciliation of `G21-S2`

> **Theorem S70(a) (Tri-Root Linear-SOS & Non-Monotone Band-Pass Violations on $y_S^{\mathrm{prod}}$ over $P_3^3 \setminus \{0\}$).**
> On the `2,088` independent subsets of $P_3^3 \setminus \{0\}$ (`35` unique $(N_1, N_2, N_3)$ triples; `441` negative entries of $p_{\mathrm{Lov}}^{\mathrm{prod}}$, `314` with $G_I^2 > 1$ across `|S| = {2: 88, 3: 140, 4: 86}`):
> 1. **Univariate $N_2$ filters stay strictly nonnegative:** Both univariate SOS filters $P_k(N_2)^2(G_I^2 - 1)$ (`k = 2`: `min_eig = +0.009180`; `k = 4`: `+0.000002`, scaled $s_2 = N_2/\max|N_2|$) and univariate polynomial band-pass $0 \le W(N_2) \le 1$ (`deg <= 4`, corroborating `G21-S2` `#361`) remain $\ge 0$ on $p_{\mathrm{Lov}}^{\mathrm{prod}}$.
> 2. **Strict degree-1 tri-root linear-SOS & non-monotone band-pass violations:**
>    - Degree-1 **tri-root linear-SOS** $(c_0 + c_1 N_1 + c_2 (N_2/10) + c_3 N_3)^2\,(G_I(0)^2 - (1 - x_0)) \ge 0$ strictly violates $y_S^{\mathrm{prod}}$ with **`min_eig = -0.096944 < 0`** (already `-0.087191 < 0` on $(1, N_1, N_2)$ alone, vs `+0.361202` on $(1, N_1, N_3)$ and `+4.010294` on $(1, N_2, N_3)$, while pure 2-point $\mathbb{E}_{y^{\mathrm{prod}}}[L^2] \ge 0$ holds to `-2.02e-15`).
>    - Non-monotone $N_2$-band-pass (`3` negative bins, worst `N_2 = 34.03444` on `|S|=3` triple-corners) achieves **`-8.014515`** (total negative mass `-8.781784`), and 3-variable polynomial band-pass $0 \le W(N_1, N_2, N_3) \le 1$ violates $p_{\mathrm{Lov}}^{\mathrm{prod}}$ starting at `deg <= 2` (`0.000 -> -1.370231 -> -4.334953 -> -5.658559`, corroborating `G21-S2`). $\square$

> **Theorem S70(b) (3-Line Irrational Infeasibility Across the Entire Schrijver Optimal Face, Exact Box-Averaged vs Translation-Invariant Reconciliation, & Universal $P_3^d$ Local-Filter Ceiling $\Phi_{\mathrm{loc}}(C_7^{\boxtimes d})$).**
> Let $\Phi_{\mathrm{loc}}(C_7^{\boxtimes d})$ denote the maximum of $7^d y_1$ over Schrijver 2-point moments $y$ on $C_7^{\boxtimes d}$ admitting a nonnegative local probability distribution $p \in \Delta(\mathcal{I}(P_3^d))$ matching **all translation-invariant** 1-point marginals ($P(u \in S) = y_1$ for all $u \in P_3^d$) and 2-point marginals ($P(\{u, v\} \subseteq S) = y_2(u - v)$ for all non-edges $\{u,v\} \subset P_3^d$).
> 1. **Exact All-$d$ Infeasibility Across the ENTIRE Optimal Face $\mathcal{F}_{\mathrm{opt}}(C_7^{\boxtimes d})$:** For **every** Schrijver-optimal primal $y \in \mathcal{F}_{\mathrm{opt}}(C_7^{\boxtimes d})$ (including Wild's strictly-interior $P_d^*$, `Thm W29.5(a)`), $\mathbb{E}_y[(N^{(\alpha_1)}(0) - 1)^2] \equiv 0$, whereas `Thm W29.1(a)` forces $m_d := \min_{S \in \mathcal{I}(P_3^d\setminus\{0\})} |N_S^{(\alpha_1)}(0) - 1| > 0$ (`m_1 = 0.109916`, `m_2 = 0.076064`, `m_3 = 0.008361`). Hence **no** $p \in \Delta(\mathcal{I}(P_3^d))$ can match the translation-invariant marginals of any $y \in \mathcal{F}_{\mathrm{opt}}(C_7^{\boxtimes d})$ (since $0 = \sum_{S\neq\{0\}} p_S (N_S^{(\alpha_1)} - 1)^2 \ge (1 - r_7^d) m_d^2 > 0$, contradiction!).
> 2. **Reconciliation with Oracle `G21-S2` (`#361`):** `G21-S2`'s `L1 = 0.000` polytope check constrained only the *box-averaged* 1-point density $\frac{1}{27}\sum_{u \in P_3^3} P(u \in S) = r_7^3$ (and box-averaged difference orbits), allowing vertex-transitivity to fail inside $P_3^3$ (**`p[{0}] = 0.000000 != r_7^3 = 0.106464`**, range $[0, 0.289719]$). Enforcing exact translation invariance makes the LP **strictly infeasible**.
> 3. **Exact One-Shot `B_d`-Compressed Values & Universal Local-Filter Ceiling:** Every pointwise nonnegative filter on $P_3^d$ — including $G_I(0)^2 \ge 1 - x_0$, every non-monotone band-pass filter, and every tri-root linear-SOS filter — is **strictly dominated** by $\Phi_{\mathrm{loc}}(C_7^{\boxtimes d})$ whenever coupled only to 2-point $\vartheta'(C_7^{\boxtimes d})$:
>
> | Power | $m_d$ | Single Irr Cut $(N^{(\alpha_1)}-1)^2 \ge m_d^2(1-x_0)$ | **Full $\Phi_{\mathrm{loc}}(C_7^{\boxtimes d})$** | Root $\Phi_{\mathrm{loc}}^{1/d}$ | Root Drop vs $\vartheta$ | $\max_{\mathcal{F}_{\mathrm{opt}}}\text{Dual Cut}$ | Schur Gap |
> |---|---:|---:|---:|---:|---:|---:|---:|
> | $C_7^{\boxtimes 1}$ | `0.109916` | `3.296460` | **`3.184623`** | `3.184623` | `-4.01%` | `-0.041777` | `+0.06053` |
> | $C_7^{\boxtimes 2}$ | `0.076064` | `10.957473` | **`10.724544`** | `3.274835` | `-1.29%` | `-0.026329` | `+0.06180` |
> | $C_7^{\boxtimes 3}$ | `0.008361` | `36.515003` | **`36.334956`** | `3.312136` | **`-0.167%`** | **`-0.005018`** | `+0.01931` |
>
> Thus $\Phi_{\mathrm{loc}}(C_7^{\boxtimes 3}) = \mathbf{36.334956}$ beats Wild's `W21-P2` non-box rational cuts (`36.517283`, `0` drop) and the single irrational cut (`36.515003`) by **`80x`** while strictly separating $\mathcal{F}_{\mathrm{opt}}(C_7^{\boxtimes 3})$, yet decays **~8x per dimension** in root drop (`4.01% -> 1.29% -> 0.167%`) and remains strictly weaker than `Las_2^+(C_7^{\boxtimes 3}) <= 35.080338` (`root = 3.273567`). $\square$

> **Theorem S70(c) (Enlarged $B_2(0)$ Local-LP & Gate `G1`/`G2`/`G3` Audit of $\Phi_{\mathrm{loc}}$).**
> 1. **Gate Audit of $\Phi_{\mathrm{loc}}$:** Passes **`G1`** (`C_5^{\boxtimes 2} = 5.000000` exact; odd powers `C_5^1 = 2.099106`, `C_5^3 = 11.141831 < 5^{3/2}` valid for $\alpha(C_5^3) = 10$) and **`G2`** (`C_7 \boxtimes C_7^c = 7.000000` exact on `|N[0]| = 15, 110` IS), while **failing `G3`** via strict supermultiplicativity (`3.1846^2 = 10.1418 < 10.7245`, `3.1846 * 10.7245 = 34.1536 < 36.3350`).
> 2. **Enlarged Box-Overlap Ball $B_2(0) = \{-2..2\}^2$ on $C_7^{\boxtimes 2}$ (`25` vertices, `6,427` IS $\to$ `922` `B_2`-orbits):** Drops from `10.724544` ($P_3^2$) to **`10.098704`** (`root = 3.177846`), still strictly above `Las_2^+(C_7^{\boxtimes 2}) = 10.008581`. $\square$

---

## 3. `Thm S71(a)–(c)` — Cluster 3 & Wild2 Cross-Pollination: `Las_2^+`/`Las_3^+` vs `W2-1(b)`/`W2-3(a)`/`KS_2` & Parity-Hyperplane Amplification Past `Thm G68`

> **Theorem S71(a) (Exact 3-Line Clique-Cube Bispectrum Identity & `Las_2^+(C_7^{\boxtimes 2})` Saturation of Wild2 `W2-1(b)` / `W2-3(a)`).**
> Because $\{0, 1\}^n$ is a clique in $C_7^{\boxtimes n}$, **every** edge-zeroed 3-point moment sequence satisfying constant-cardinality marginalization $\sum_b y_3(0, a, b) = (7^n y_1) y_2(0, a)$ obeys $\mathbb{E}[N_{\{0,1\}^n}^3] = \mathbb{E}[N_{\{0,1\}^n}^2] = \mathbb{E}[N_{\{0,1\}^n}] = p_n$, hence satisfies `Thm W2-3(a)`'s exact mod-7 wraparound bispectrum law $\mathrm{Tri} \equiv (1 - p_n)(1 - 2 p_n)$ identically. Crucially, **PSD moment positivity** separates genuine packings from the non-PSD pairwise-product ansatz `S37(e)`: on $C_7^{\boxtimes 2}$, `Las_2^+(C_7^{\boxtimes 2}) = 10.008581` (already beating full-clique `KS_2 = 10.500` [`#354`] by `-0.4914`) reproduces exact `S_2` (`10`) on **both** Wild2's `W2-1(b)` distance-2/distance-3 clustering AND `W2-3(a)`'s full bispectrum decomposition:
>
> | Model on $C_7^{\boxtimes 2}$ | $\alpha$ | $\mathbb{E}[d_2\text{-nbrs} \mid 0 \in I]$ | $\mathbb{E}[d_3\text{-nbrs} \mid 0 \in I]$ | $\frac{d_2}{d_2+d_3}$ | `W2-3(a)` `Tri` (`RHS`) | `AAA` | `KKK` |
> |---|---:|---:|---:|---:|---:|---:|---:|
> | Lovász $\ell^{\otimes 2}$ / `S37(e)` | `11.006916` | `5.7802` | `4.2267` | `0.5776` | `-0.08513` (`-0.08088`) | **`+0.11898`** (wrong sign) | `-0.00011` |
> | **`Las_2^+(C_7^{\boxtimes 2})`** | **`10.008581`** | **`4.4059`** | **`4.6029`** | **`0.4891`** | **`-0.11598`** (`-0.11601`) | **`-0.01175`** | **`-0.01858`** |
> | **Exact `S_2` (`10`)** | **`10.000000`** | **`4.4000`** | **`4.6000`** | **`0.4889`** | **`-0.11620`** (`-0.11620`) | **`-0.01040`** | **`-0.01914`** |
>
> $\square$

> **Theorem S71(b) (First-Ever Zero-Solver-Trust Strict Separation `Las_3^+(C_7^{\boxtimes 2}) < Las_2^+(C_7^{\boxtimes 2})` — Synthesizing Oracle `G21-S1(1)` `#361`).**
> Standalone verification confirms the exact 6-point geometry `K_tot = 1 + 20 + 212 = 233` and rank-1 complex-Hermitian PSD feasibility of exact `S_2` across all `10/10` `233x233` blocks (`err = 4.71e-15`). Oracle `G21-S1(1)`'s ergodic zero-solver-trust dual certificate establishes the first-ever strict level-3 separation on $C_7^{\boxtimes 2}$ (with `C_5^2` Gate `G1` calibrated `4.9987 <= Las_3^+(C_5^2) = 5.0000 <= 5.0007`), completing the exact $C_7^{\boxtimes 2}$ upper-bound hierarchy:
> $$\vartheta = \vartheta' = 11.006916 \;>\; \Phi_{\mathrm{loc}}(P_3^2) = 10.724544 \;>\; \mathrm{KS}_2 = 10.500000 \;>\; \Phi_{\mathrm{loc}}(B_2) = 10.098704 \;>\; \mathrm{Las}_2 = 10.012778 \;>\; \mathrm{Las}_2^+ = 10.008590 \;>\; \mathbf{\mathrm{Las}_3^+ \le 10.005138} \;\ge\; \alpha = 10.$$
> `Las_3^+` closes **`> 40%`** of the `+0.008590` `Las_2^+` ghost by shifting dual PSD mass from `(0,1)`-dominated `Las_2^+` (`105.38` vs `(3,3): 6.10`) into mixed/kernel 3-set modes (`(1,2): 26.52`, `(2,3): 25.67`, `(1,3): 25.60`, `(3,3): 13.09`). $\square$

> **Theorem S71(c) (Parity-Hyperplane `Las_2^+` Amplification Past Fourier `Thm G68` Schrijver Separation — Synthesizing `Thm S69(c)` & Oracle `G21-S1(2)` `#361`).**
> Standalone exact $S_4 \times \{\pm 1\}$ LP (`20` dual orbits, `N = 343, deg = 18, K = 162`) confirms $\vartheta(C_7^{\boxtimes 4}[\mathbf{1}^\perp]) = 56.428497$ and $\vartheta'(C_7^{\boxtimes 4}[\mathbf{1}^\perp]) = 55.104943$ (`-2.35%`). Combining `Thm S69(c)` ($n = 3$) with Oracle `G21-S1(2)`'s zero-solver-trust sandwich (`50.400207 <= Las_2^+ <= 51.978777`):
>
> | Parity Hyperplane | $N$ | $\vartheta$ | $\vartheta'$ (`% vs th`) | **`Las_2^+`** | `% vs th'` | `% vs th` |
> |---|---:|---:|---:|---:|---:|---:|
> | $C_7^{\boxtimes 3}[\mathbf{1}^\perp]$ | `49` | `15.175877` | `15.175877` (`0.00%`) | **`14.000000` (`= \alpha`)** | **`-7.75%`** | **`-7.75%`** |
> | $C_7^{\boxtimes 4}[\mathbf{1}^\perp]$ | `343` | `56.428497` | `55.104943` (`-2.35%`) | **`[50.4002, 51.9788]`** (raw `50.557`) | **`-5.67%..-8.54%`** | **`-7.89%..-10.68%`** |
>
> Thus 4-point PSD (`Las_2^+`) **sustains and amplifies** parity-hyperplane separation far past Schrijver $\vartheta'$ (`-7.75%` at $n=3$ $\to$ **`-7.89%..-10.68%`** at $n=4$), directly contrasting `Thm G68`'s Schrijver peak-and-extinction trajectory. $\square$

---

## 4. Gen 22 Tier-1 Pivot (What Remains Genuinely Unsealed)

1. **Higher-Order PSD + Global Active-Dual Coupling (Beyond Fixed-Box Local LP):** `Thm S70(b)` seals **all** fixed-box $P_3^d$ local filters coupled only to 2-point $\vartheta'$ (`~8x` root-drop decay per dimension), while `Thm S71(b)` shows 6-point mixed/kernel modes `(1,3)/(2,3)/(3,3)` kill the `Las_2^+` ghost on $C_7^{\boxtimes 2}$. The live Tier-1 question is whether **global** spectral/higher-order PSD constraints (coupling `Las_2^+`/`Las_3^+` with Wild's irrational $N^{(\alpha_1)}$ active-dual spanning law or Wild2's $n^*=13$ bispectrum sign flip) survive asymptotically.
2. **Parity-Hyperplane `Las_2^+` vs `Thm G68` $n = 7$ Extinction & Constant-Rate Subspaces:** `Thm S71(c)` proves `Las_2^+` amplifies from `-7.75%` ($n=3$) to `-7.89%..-10.68%` ($n=4$) on $C_7^{\boxtimes n}[\mathbf{1}^\perp]$. Gen 22 should test whether `Las_2^+` survives on Fourier's constant-rate codim-$k$ parity subspaces (`(6,2)`, `(8,4)`) and higher-$n$ hyperplanes where Schrijver extinguishes, and whether a $\boxtimes$-submultiplicative relaxation (`G3` PASS) can inherit this drop!
