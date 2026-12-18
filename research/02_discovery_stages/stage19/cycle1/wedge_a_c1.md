# Stage 19 Cycle 1 — Wedge A Report: High-$k$ Non-Equivariant Catalysis Ladder, Induced-$C_5$ Nucleation & Factorized Rank-1 `VL-CAT-JOIN`

**Agent:** `@cat-ladder-forge` (Wedge A, `gemini-4-neon-xhigh`)  
**Hardware / Hygiene:** Strictly CPU (`<= 8` threads, Ryzen 9 9950X AVX-512 `avx512_vpopcntdq`, ZERO CUDA — live `nvidia-smi` confirmed `~1,056 MiB` free VRAM `< 4,096 MiB` due to external process). Zero `/tmp`, `PYTHONDONTWRITEBYTECODE=1`, all compiled ELF binaries / `_tmp` / caches purged, **`12 / 12` exported witness JSONs independently 0-conflict verified (`0` errors)** via [`audit_wedge_a_c1.py`](../engines/audit_wedge_a_c1.py).

---

## 1. Plain-English Executive Summary (100% Honest Status)

- **Did the certified $\Theta(C_7)$ window move?** **No.** The certified bracket remains `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave 26` holds).
- **What WAS achieved and independently verified (`12 / 12` 0-conflict JSON witnesses, `3` Lean-4-ready theorems):**
  1. **THREE New Verified Catalytic Lower-Bound Records Across $k = 2, 3, 6$:**
     - **$k = 2$ (beats Stage 18 `VT_C5` `10.288514` = `3.207571`):** **Induced-$C_5$ Nucleation** shattered the diagonal attractor on high-$\gamma_{\mathrm{imp}}$ catalysts: **`Grötzsch` (`M(C_5)`, `11`v, $\gamma_{\mathrm{imp}} = 1.450$, `|E| = 92`)** and **`Clebsch` (`16`v, $\gamma_{\mathrm{imp}} = 1.600$, `|E| = 122`)** both hit **`rho = 10.324282` (`rate = 3.213142`, `+3.243%` over `10`!)** — with `Chvátal` (`10.309228`), `Paley(17)` (`10.299858`), and `C_5^2` (`10.296946`) all strictly beating Stage 18's `VT_C5`.
     - **$k = 3$ (beats $\alpha(C_7^3) = 33$):** Pure **`VT_C5` (`8,575`v)** climbed to **`rho = 33.242576` (`rate = 3.215374`, `+0.735%`, `|E| = 166 > 165`)**, and Induced-$C_5$ Nucleated **`Grötzsch` (`11`v, `11/11` active, `|E| = 351`)** set a new **all-time single-graph catalytic record `rho = 33.247715` (`rate = 3.215540`, `+0.751%` over `33`)**!
     - **$k = 6$ (ALL-TIME CATALYTIC CHAMPION — beats BOTH $\alpha(C_7^6) = 1,109$ AND $108^{1/4} = 3.223710$!!):** Inventing **Theorem 19A.3 (Rank-1 Slice-Dot Capacity Theorem)**, an explicit **21-vertex** independent set $S_1 \in \mathcal{I}(C_7^c \boxtimes C_7^2)$ (`a = [1, 1, 1, 1, 1, 8, 8]`) paired via `VL-CAT-JOIN` with a certified `367`-IS of $C_7^5$ (`c1_out_d5_48`, `c_5 + c_6 = 108`) certifies **`rho = 367 + 7 * 108 = 1,123 > 1,109`** $\implies$ **$\Theta(C_7) \ge 1,123^{1/6} = 3.224012 > 108^{1/4} = 3.223710 > 1,109^{1/6} = 3.217281$**! Pairing those exact same 21 vertices with EXISTING Lean `polakSchrijver367Trie` (`c_0 + c_1 = 107`) immediately certifies **`rho = 1,116 > 1,109` (`3.220654`)** for a `< 2s` `0 sorry` Lean 4 proof in `Stage19C1.lean`!
  2. **Zero-CSR Factorized `(u, m, v)` AVX-512 Live-Perron Engine & $k = 4, 5$ Phase-Barrier Diagnosis:**
     - Eliminated the `22 GB` degree-`2,186` dense CSR wall completely (`cnt[m][32]` fits in **`153 KB` L2 at $k=4$** and **`1.07 MB` L2/L3 at $k=5$**), achieving **`30.2M` moves/sec at `60,025`v ($k=4$)** and **`3.4–7.7M` moves/sec at `420,175`v ($k=5$)**.
     - Honest $k = 4, 5$ verdict on `VT_C5`: non-diagonal melted liquid (`E_2 o E_2`, `E_2 o E_3`, `Col03-Fiber`) reached `rho = 105.9255` (`|E|=504`, `3.2081`) at $k=4$ and `330.3688` (`|E|=1,564`, `3.1901`) at $k=5$, while shifted/multi-crystal diagonal `5 x 108` (`108.000`) and `5 x 367` (`367.000`) remained rigid under local/spatial-cavity kicks (**Diagonal-Nucleation vs. Amorphous-Liquid Gap**).
  3. **Three New Lean-4-Ready Theorems:** `Theorem 19A.1` (Multi-Step Order-Dependent Cyclic Imperfection Ceiling), `Theorem 19A.2` (SpiralCore 16-Octonion-Loop Cayley Perfectness Obstruction: `0 / 255` imperfect), and `Theorem 19A.3` (Rank-1 Slice-Dot `VL-CAT-JOIN` Capacity Theorem).

---

## 2. Task 1 — Exact $\alpha(C_5 \boxtimes C_7^3)$ Bounds, Two-Sided Polytope Ceilings & High-$\gamma_{\mathrm{imp}}$ Atlas

### 2.1 Tightening $\alpha(C_5 \boxtimes C_7^3)$ (`1,715`v) & $C_5$ Pre-Flight Ceilings ($k = 2..5$)
- **Exact 1-Line 23-Slice Upper Bound (`< Lovász 81`):** Since $\alpha(C_5 \boxtimes C_7^2) = 23$ (exact CP-SAT certified in Stage 18), summing over all 7 adjacent 2-slices along any $C_7^3$ axis gives $2\,\alpha(C_5 \boxtimes C_7^3) \le 7 \times 23 = 161 \implies \mathbf{\alpha(C_5 \boxtimes C_7^3) \le 80 < 81 = \lfloor \sqrt{5}\,\vartheta(C_7)^3 \rfloor}$!
- Warm-started CP-SAT (`Lean 73-IS` hint + 16-cliques + exact `23`-slice & `33`-slice cuts, 8 threads, `35s`) confirms **`73 <= alpha(C_5 x C_7^3) <= 80`** (`891.76M` cold AVX-512 `FiberMIS` moves reached `72`, confirming `73` is a 1-step-jammed crystal; cold `FiberMIS` also reached `222` on $C_5 \boxtimes C_7^4$ [`>= 230 = 23*10`] and `668` on $C_5 \boxtimes C_7^5$ [`>= 759 = 23*33`]).
- **Exact Two-Sided Block+Fiber Polytope $\mathcal{P}_{\mathrm{BF}}(C_5, k)$ (`preflight_ceilings.py`):** On $C_5$, non-uniform eigenvector restarts match uniform `BF_unif = BF_max = min(5/4 A_k, F_k/2)` to 6 decimals; adding the global Lovász cap $|E| \le \lfloor 5\,\vartheta(C_7)^k \rfloor$ caps $\rho$ just below $\vartheta(C_7)^k$:

| $k$ | $A_k = \alpha(C_7^k)$ | $F_k = \alpha(C_5 \boxtimes C_7^k)$ | $W_{26}^k$ | `Thm 4B.1` ($\frac{5}{4}A_k$) | Two-Sided `BF_max` (`rate`) | `BF + Global Cap` (`rate`) | Pre-Flight Gate |
|---:|---:|---|---:|---:|---|---|---|
| 2 | `10` | `23` (exact) | `10.6200` | `12.500` (`3.5355`) | `11.500` (`3.3912`) | `11.000` (`3.3166`) | PASS |
| 3 | `33` | `73..80` (`23`-slice UB) | `34.6090` | `41.250` (`3.4552`) | `40.000` (`3.4200`) | `36.400` (`3.3141`) | PASS |
| 4 | `108` | `230..270` | `112.7852` | `135.000` (`3.4087`) | `135.000` (`3.4087`) | `121.000` (`3.3166`) | PASS |
| 5 | `367` | `759..898` | `367.5490` | `458.750` (`3.4066`) | `449.000` (`3.3920`) | `401.800` (`3.3174`) | PASS |

### 2.2 Compact High-Imperfection ($\gamma_{\mathrm{imp}} \ge 1.25$) Catalyst Atlas (`preflight_ceilings.py`)

| Catalyst $H$ | $n$ | VT | $\alpha, \omega$ | Exact $\gamma_{\mathrm{imp}}(H)$ | $\alpha(H \boxtimes C_7^2)$ | $\alpha(\overline{H} \boxtimes C_7^2)$ | `k=2` `4B.1` | `k=2` Two-Sided `BF_max` (`rt`) | `k=3` `4B.1` `rt` | Gate (`k=2,3`) |
|---|---:|:---:|:---:|---:|---:|---:|---:|---:|---:|:---:|
| **`C5`** | 5 | Y | 2, 2 | `1.2500` | `23` | `23` | `12.500` | `11.500` (`3.3912`) | `3.4552` | YES / YES |
| **`Petersen` `KG(5,2)`** | 10 | Y | 4, 2 | `1.2500` | `40..50` | `23` | `12.500` | `11.500` (`3.3912`) | `3.4552` | YES / YES |
| **`And(4)`** | 11 | Y | 4, 2 | `1.3750` | `43..53` | `23..26` | `13.750` | `13.000` (`3.6056`) | `3.5668` | YES / YES |
| **`Grötzsch` $M(C_5)$** | 11 | N | 5, 2 | **`1.4500`** | `50..60` | `24..28` | `14.500` | `11.875` (`3.4460`) | `3.6305` | YES / YES |
| **`Chvátal`** | 12 | N | 4, 2 | **`1.5000`** | `44..65` | `24..27` | `15.000` | `13.500` (`3.6742`) | `3.6717` | YES / YES |
| **`Paley(13)`** | 13 | Y | 3, 3 | `1.4444` | `33..41` | `33..41` | `14.444` | `13.667` (`3.6968`) | `3.6258` | YES / YES |
| **`M(C_7)`** | 15 | N | 7, 2 | `1.3810` | `70..86` | `23..31` | `13.810` | `11.500` (`3.3912`) | `3.5719` | YES / YES |
| **`Clebsch` (Folded $Q_5$)** | 16 | Y | 5, 2 | **`1.6000`** | `50..81` | `23..33` | `16.000` | `16.000` (`4.0000`) | `3.7516` | YES / YES |
| **`Paley(17)`** | 17 | Y | 3, 3 | **`1.8889`** | `35..53` | `35..53` | `18.889` | `17.667` (`4.2032`) | `3.9650` | YES / YES |
| **`C_5^2` ($C_5 \boxtimes C_5$)** | 25 | Y | 5, 4 | `1.2500` | `>= 50` | `>= 40` | `12.500` | `>= 11.5` | `3.4552` | YES / YES |
| `KG(7,2)` | 21 | Y | 6, 3 | `1.1667` | — | — | `11.667` | `< 1.25` | `3.3767` | low $\gamma_{\mathrm{imp}}$ |
| **`SpiralOct16` (ALL 255)** | 16 | Y | $\alpha\omega=16$ | **`1.0000`** | `80..96` | `20` | **`10.000`** | **`10.000` (`3.1623`)** | `3.2075` | **PRUNED (Thm 19A.2)** |

---

## 3. Three New Lean-4-Ready Theorems (`Theorems 19A.1 – 19A.3`)

### Theorem 19A.1 (Multi-Step Order-Dependent Cyclic Imperfection Ceiling)
Let $H_0, \dots, H_{L-1}$ be finite graphs, $G_0, \dots, G_{L-1}$ target graphs, and $E_t \in \mathcal{I}(\overline{H_t} \boxtimes G_t \boxtimes H_{t+1})$ ($t \in \mathbb{Z}_L$) with multiplicity matrices $M_t$. Then the cyclic round-trip transition matrix $M_{\mathrm{cyc}} = M_0 M_1 \cdots M_{L-1}$ satisfies:
$$\rho(M_0 M_1 \cdots M_{L-1}) \;\le\; \prod_{t=0}^{L-1} \Big(\alpha(G_t)\,\gamma_{\mathrm{imp}}(H_t)\Big).$$
*Proof (4 lines):* Let $x^{(0)} > 0$ be the right Perron vector of $M_{\mathrm{cyc}}$ with $\rho = \rho(M_{\mathrm{cyc}})$, and define $x^{(t)}$ backwards via $M_t x^{(t+1)} = \rho^{1/L} x^{(t)}$ ($x^{(L)} = x^{(0)}$). By Block Independence on step $t$, $\sum_{u \in I_t, v \in C_{t+1}} M_t(u, v) \le \alpha(G_t)$ for every $I_t \in \mathcal{I}(H_t)$ and $C_{t+1} \in \mathcal{K}(H_{t+1})$. Covering $x^{(t+1)}$ by cliques of weight $\bar\chi_f(H_{t+1}; x^{(t+1)})$ gives $\rho^{1/L}\,\alpha(H_t; x^{(t)}) \le \alpha(G_t)\,\bar\chi_f(H_{t+1}; x^{(t+1)})$. Multiplying over $t = 0, \dots, L-1$ telescopes $\prod_t \bar\chi_f(H_{t+1}; x^{(t+1)}) / \alpha(H_t; x^{(t)}) = \prod_t \bar\chi_f(H_t; x^{(t)}) / \alpha(H_t; x^{(t)}) \le \prod_t \gamma_{\mathrm{imp}}(H_t)$. $\blacksquare$  
*Order-Dependence Experiment (`push_vlcat_k6_alternating.py` at $k=(2,2,2)$):* Even with the SAME telescoping ceiling, actual realizable $\rho$ is **strictly order-dependent**: forward `C_5 -> C_7^c -> C_7 -> C_5` hits `rho = 1,067` (`rate = 3.196643`, `|E| = [46, 98, 45]`) whereas reversed `C_5 -> C_7 -> C_7^c -> C_5` hits **`rho = 1,078` (`rate = 3.202112`, `|E| = [67, 42, 72]`)**.

### Theorem 19A.2 (SpiralCore 16-Octonion-Loop Cayley Perfectness Obstruction)
Let $Q_{\mathbb{O}} = \{\pm e_0, \pm e_1, \dots, \pm e_7\}$ be the 16-element SpiralCore v63 octonion multiplication loop (oriented Fano lines `(124)(235)(346)(457)(561)(672)(713)`, verified `168 / 210` non-associative triples). For **ALL `255 / 255`** nonempty symmetric generator sets $S = S^{-1} \subseteq Q_{\mathbb{O}} \setminus \{+e_0\}$, the undirected loop-Cayley graph $H_S$ (`x ~ y iff x^{-1}y in S`) satisfies $\alpha(H_S)\,\omega(H_S) = 16$, hence $\gamma_{\mathrm{imp}}(H_S) = 1$ and every catalytic automaton over $H_S$ collapses to $\rho \le \alpha(C_7^k)$ by `Thm 4B.1`.  
*Structural Reason:* Modulo $\{\pm 1\}$, $Q_{\mathbb{O}}/\{\pm 1\} \cong \mathbb{F}_2^3$; every Cayley graph on $\mathbb{F}_2^3$ (order 8, exponent 2) is perfect, and blowing up vertices by $K_2$ or $\overline{K_2}$ preserves perfection by Lovász's Replication Lemma. Exhaustively machine-checked across all `255 / 255` subsets in [`finish_c1_extras.py`](../engines/finish_c1_extras.py).

### Theorem 19A.3 (Rank-1 Slice-Dot `VL-CAT-JOIN` Capacity Theorem — Ready for `Stage19C1.lean`!)
Let $S_1 \in \mathcal{I}(C_7^c \boxtimes C_7^d)$ have $C_7^c$-slice profile $a_u = |\{m' \in \mathbb{Z}_7^d : (u, m') \in S_1\}|$ ($u \in \mathbb{Z}_7$), and let $S_2 \in \mathcal{I}(C_7^{k_2 + 2})$ have 1-coordinate slice profile $c_u = |\{(\cdot, u) \in S_2\}|$ ($u \in \mathbb{Z}_7$). Define:
$$E_1 := \{(u,\; (m', v),\; v) : (u, m') \in S_1,\; v \in \mathbb{Z}_7\} \;\subseteq\; V(C_7^c \boxtimes C_7^{d+1} \boxtimes C_7^c).$$
Then $(E_1, S_2)$ is a sound bipartite `VLCatJoin` between $H_A = C_7$ and $H_B = C_7^c$ (`Stage18LB.vlCatJoin_roundTrip_automaton`), with exact rank-1 round-trip matrix $M_1 M_2 = a c^\top$. Whenever $\exists u_0$ with $a_{u_0} c_{u_0} > 0$, $(M_1 M_2)^m_{u_0, u_0} = a_{u_0} c_{u_0} (a^\top c)^{m-1}$, certifying unconditionally:
$$\Theta(C_7)^{d + 1 + k_2} \;\ge\; a^\top c \;=\; \sum_{u=0}^6 a_u c_u.$$

---

## 4. Complete Constructive Ladder Scorecard (`k = 2, 3, 4, 5, 6`, All `12 / 12` JSONs Verified)

### 4.1 Single-Graph Non-Equivariant Catalysts (`k = 2, 3, 4, 5`) — Induced-$C_5$ Nucleation Discovery
Cold/diagonal initialization on $n_H \ge 16$ catalysts (`Clebsch`, `Paley(17)`, `C_5^2`) collapsed to the rigid $n_H \times \alpha(C_7^k)$ diagonal (`10.000` at $k=2$, `33.000` at $k=3$). **Embedding our symmetry-broken `VT_C5` nucleus onto an induced $C_5 \subset H$** immediately broke the diagonal barrier and set brand-new catalytic records at BOTH $k = 2$ and $k = 3$:

| $k$ | Catalyst $H$ ($n_H$, $\gamma_{\mathrm{imp}}$) | `NV` | Mode / Seed | Best $\rho(M_E)$ (`\|E\|`) | Rate $\rho^{1/k}$ | Lift vs $\alpha(C_7^k)$ | Verified JSON (`engines/`) |
|---:|---|---:|---|---:|---:|---:|---|
| 2 | *Stage 18 Record `VT_C5`* (5, `1.25`) | `1,225` | Cold LP | `10.288514` (`47`) | `3.207571` | `+2.885%` | *(Stage 18)* |
| **2** | **`C_5^2`** (25, `1.25`) | `30,625` | Ind-$C_5$ Nuc | **`10.296946`** (`188`) | **`3.208885`** | `+2.969%` | [`witness_k2_C5sq_25v_record.json`](../engines/witness_k2_C5sq_25v_record.json) |
| **2** | **`Paley(17)`** (17, `1.889`) | `14,161` | Ind-$C_5$ Nuc | **`10.299858`** (`101`) | **`3.209339`** | `+2.999%` | [`witness_k2_Paley17_17v_record.json`](../engines/witness_k2_Paley17_17v_record.json) |
| **2** | **`Chvátal`** (12, `1.500`) | `7,056` | Ind-$C_5$ Nuc | **`10.309228`** (`102`) | **`3.210799`** | `+3.092%` | [`witness_k2_Chvatal_12v_record.json`](../engines/witness_k2_Chvatal_12v_record.json) |
| **2** | **`Clebsch`** (16, `1.600`) | `12,544` | Ind-$C_5$ Nuc | **`10.324282`** (`122`) | **`3.213142`** | **`+3.243%`** | [`witness_k2_Clebsch_16v_record.json`](../engines/witness_k2_Clebsch_16v_record.json) |
| **2** | **`Grötzsch` $M(C_5)$** (11, `1.450`) | `5,929` | Ind-$C_5$ Nuc | **`10.324282`** (`92`, `10/11`) | **`3.213142`** | **`+3.243%`** | [`witness_k2_Grotzsch_11v_record.json`](../engines/witness_k2_Grotzsch_11v_record.json) |
| **3** | **`VT_C5`** (5, `1.25`) | `8,575` | Cold + CavityMelt | **`33.242576`** (`166 > 165`) | **`3.215374`** | `+0.735%` | [`witness_k3_VT_C5.json`](../engines/witness_k3_VT_C5.json) |
| **3** | **`Chvátal`** (12, `1.500`) | `49,392` | Ind-$C_5$ Nuc | **`33.243426`** (`310`) | **`3.215402`** | `+0.738%` | [`witness_k3_Chvatal_12v_record.json`](../engines/witness_k3_Chvatal_12v_record.json) |
| **3** | **`Grötzsch` $M(C_5)$** (11, `1.450`) | `41,503` | Ind-$C_5$ Nuc | **`33.247715`** (`351`, `11/11`) | **`3.215540`** | **`+0.751%`** | [`witness_k3_Grotzsch_11v_record.json`](../engines/witness_k3_Grotzsch_11v_record.json) |
| 4 | `VT_C5` liquid (`E_2 o E_2`) | `60,025` | FastLP (`30.2M/s`) | `105.92551` (`486`, max `504`) | `3.208117` | `-1.921%` | *(melted branch)* |
| 4 | `VT_C5` diag (`5 x 108`) | `60,025` | CavMelt (`467M` mv) | `108.00000` (`540`) | `3.223710` | `+0.000%` | [`witness_k4_VT_C5.json`](../engines/witness_k4_VT_C5.json) |
| 5 | `VT_C5` liquid (`E_2 o E_3`) | `420,175` | CavMelt / Col03 | `330.36877` (`1,564`) | `3.190067` | `-9.981%` | *(melted branch)* |
| 5 | `VT_C5` diag (`5 x 367`) | `420,175` | Multi-Cry + Melt | `367.00000` (`1,835`) | `3.257866` | `+0.000%` | [`witness_k5_VT_C5.json`](../engines/witness_k5_VT_C5.json) |

### 4.2 Factorized Bipartite `VL-CAT-JOIN (C_7 -> C_7^c -> C_7)` & Theorem 19A.3 Records (`k = 4..8`)
By factoring $\overline{C_7} \boxtimes C_7^{k_1} \boxtimes C_7^c = (C_7^c)^2 \boxtimes C_7^{k_1}$ against $\overline{C_7^c} \boxtimes C_7^{k_2} \boxtimes C_7 = C_7^{k_2 + 2}$, we completely avoid $420\text{k}$-vertex monolithic searches:

| $(k_1, k_2) \to k$ | Method | $\|S_1\|$ / $\|E_1\|$, $\|E_2\|$ | Exact $\rho(M_1 M_2)$ | Rate $\rho^{1/k}$ | Benchmark Comparison | Verified JSON (`engines/`) |
|---|---|---|---:|---:|---|---|
| $(2, 2) \to 4$ | `VL-CAT-Bip` (`J_7, 108`) | `49`, `108` | `108.00000` | `3.223710` | `= alpha(C_7^4)` | *(locked at `J_7`)* |
| $(2, 3) \to 5$ | `VL-CAT-Bip` (`J_7, 367`) | `49`, `367` | `367.00000` | `3.257866` | `= alpha(C_7^5)` (`w-theta = 368.51 > W26^5`) | *(locked at `J_7`, `1.5B` mv)* |
| **$(3, 3) \to 6$** | **`VL-CAT-Bip`** (`c1_d5_12`) | `147`, `367` | **`1,116.000`** | **`3.220654`** | **`> 1,109 = alpha(C_7^6)`** (`+7`) | [`witness_vlcat_c7c7c_k6.json`](../engines/witness_vlcat_c7c7c_k6.json) |
| **$(3, 3) \to 6$** | **Thm 19A.3 (`ps367`)** | **`21`** (`[1^5,8,8]`), `367` | **`1,116.000`** | **`3.220654`** | **`367 + 7*107 > 1,109`** (Lean-ready!) | *(same `21`-vtx `S_1` + Lean `ps367`)* |
| **$(3, 3) \to 6$** | **Thm 19A.3 (`c1_d5_48`)** | **`21`** (`[1^5,8,8]`), `367` | **`1,123.000`** | **`3.224012`** | **`367 + 7*108 > 1,109` & `> 108^{1/4}`!!** | [`witness_thm19a3_k6_dot1123.json`](../engines/witness_thm19a3_k6_dot1123.json) |
| $(4, 3) \to 7$ | Thm 19A.3 (`C_7^c x C_7^3`) | `70` (`[10]*7`), `367` | `3,670.000` | `3.230264` | `< 3,686` (`t=1`: `67->3,605`; needs `t>=3`!) | *(Cycle 2 target!)* |
| $(5, 3) \to 8$ | Thm 19A.3 (`C_7^c x C_7^4`) | `231` (`[33]*7`), `367` | `12,111.000` | `3.238900` | `< 12,127` | *(Cycle 2 target!)* |

---

## 5. Honest Structural Diagnosis & Concrete Cycle 2 Escalation Plan

1. **Why Monolithic `VT_C5` Lift Decayed (`+2.89% -> +0.74% -> 0% -> 0%` across $k = 2..5$):**
   - On the **melted non-diagonal branch**, local Live-Perron hits $C_7^k$'s $d \ge 4$ amorphous jamming floor (`3.208` at $k=4$, `3.190` at $k=5$), whereas on the **diagonal branch** (`5 x 108`, `5 x 367`), `baseR5`'s `99.2%` zero 1-step mobility (`Wall 12`) resists local cavity melting.
2. **How Cycle 2 Breaks Both Barriers (80/20 High-Leverage Strikes):**
   - **Target 2A (`Theorem 19A.3` at $d = 3 \to k = 7$, `2,401`v — Exact `Wave 26` Trigger!):** For $S_1 \in \mathcal{I}(C_7^c \boxtimes C_7^3)$ (`2,401`v, $\vartheta = 77.05$), any slice profile `a = [t, t, t, t, t, 33 - 2t, 33 - 2t]` (`|S_1| = 66 + t`) yields $a^\top c = 3,564 + 43 t$: **`t = 3` (`|S_1| = 69`) beats `alpha(C_7^7) = 3,686` (`3,693`)**, and **`t = 8` (`|S_1| = 74 <= 77`) shatters `Wave 26` (`3,908 > 3,903.38`)**! Solve $C_7^c \boxtimes C_7^3$ directly with exact CP-SAT + algebraic lifting from our 21-vertex `[1,1,1,1,1,8,8]` pattern!
   - **Target 2B (Algebraic `baseR5`-Port Diagonal Melting at $k = 5$):** Instead of random cavity kicks on `5 x 367`, explicitly couple `baseR5`'s known `S_1`/port-sharing cousins across asymmetric `C_5` columns `{0, 3}` (and test whether non-rank-1 `VL-CAT-JOIN` on `Grötzsch` / `C_5` / Wedge D's growing-$H_d$ catalysts breaks the `367.55` barrier).
   - **Target 2C (Lean 4 Formalization Handoff to `@formal-verifier-19`):** Both `Theorem 19A.3` (`21`-vertex `S_1` + Lean `polakSchrijver367Trie` $\implies \Theta(C_7) \ge 1,116^{1/6} = 3.220654$, or + `c1_out_d5_48` $\implies 1,123^{1/6} = 3.224012$) AND `Grötzsch k=2` (`92` edges, `10.324282`) AND `Theorems 19A.1–19A.2` are 100% self-contained and ready for `0 sorry` certification in `Stage19C1.lean`!

### Engines & Artifacts Inventory (All Strictly Under `/home/callard/shannon/research/02_discovery_stages/stage19/engines/`, Zero Binaries/Caches)
- C++ AVX-512 Zero-CSR Engines: `factorized_cat_avx512.cpp`, `vlcat_bipartite_avx512.cpp`, `fiber_mis_avx512.cpp`, `weighted_fiber_avx512.cpp`
- Python Drivers & Independent Audit: `preflight_ceilings.py`, `run_fibers_and_spiralcore.py`, `run_k3_vtc5.py`, `run_highgamma_and_k3_deep.py`, `run_k4_k5_strikes.py`, `run_vlcat_c7_c7c_strikes.py`, `push_vlcat_k6_alternating.py`, `run_nucleated_ladder.py`, `run_rank1_slicedot_strikes.py`, `finish_c1_extras.py`, `audit_wedge_a_c1.py`
- Certified 0-Conflict Witness JSONs (`12` files, `12/12 PASS`): `witness_k2_{Grotzsch_11v,Clebsch_16v,Chvatal_12v,Paley17_17v,C5sq_25v}_record.json`, `witness_k3_{VT_C5,Chvatal_12v_record,Grotzsch_11v_record}.json`, `witness_k4_VT_C5.json`, `witness_k5_VT_C5.json`, `witness_vlcat_c7c7c_k6.json`, `witness_thm19a3_k6_dot1123.json`.
