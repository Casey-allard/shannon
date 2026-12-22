# Team `Beta-Asym-Spectrum-From-Total-Chain` — Chunk 13 Report

**Program:** Dual-Frontier First-Principles Program for $\Theta(C_7)$ (`chunk13/beta_asym_chain/`)  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`  
**Runtime:** `59.49 s`, exit `0`, **zero warnings under `-W error`** (`-m py_compile` clean)  
**Deliverables:** [script.py](script.py) · [goal_b_c74_cb7.cpp](goal_b_c74_cb7.cpp) · [goal_b_push_233.cpp](goal_b_push_233.cpp) · [goal_b_gradient_push.cpp](goal_b_gradient_push.cpp) · [results.json](results.json) (`136,258` bytes, strict RFC 8259 JSON, `allow_nan=False`, zero compiled binaries, zero `__pycache__`, zero arbitrary `time_limit` caps on exact MILPs) · [REPORT.md](REPORT.md)  
**Constants:** $\vartheta(C_7) = 3.3176672074$, $\vartheta(\overline{C_7}) = 2.1099162642$, $\Theta_{\mathrm{LB}}(C_{23}) = 3.2588407547$, $r_0 = 1/\Theta_{\mathrm{LB}} = 0.3068575838$, $1/r_0^4 = 112.7853151065$, $\vartheta(H_8) = 3.3016943763$, $\vartheta(C_{13}) = 6.4041685666$.

---

## Executive Summary

| Task | Verdict | Headline Certified Result |
|---|---|---|
| **Goal A1 — Extended Disjoint-Union & Strong-Product Poset + Coupled Vrana System** | **`PROVED` + `EXACT_NUMERICAL`** | Verified the exact 9-chain $K_2 < H_1 < \overline{C_7} < C_5 < P_6 < H_8 < C_7 < \overline{H_1} < K_1$ ($\overline{H_8} \equiv P_6 \equiv \overline{K_3}$). Solved **17 strong products** to **exact $(\alpha, \bar\chi)$ optimality** with zero time limits via `HiGHS` maximal-clique set-cover MILPs (`25..108` cliques!), discovering **$\alpha(H_8 \boxtimes \overline{C_7}) = 6 < 7 = \alpha(C_7 \boxtimes \overline{C_7})$** (proving $H_8 \boxtimes \overline{C_7} < C_7 \boxtimes \overline{C_7}$ strictly) and `C_7⊠C̄_7: χ̄=11`, `C_7^2: χ̄=14`, `H_8^2: χ̄=14`, `H̄_1^2: χ̄=23`. Proved **30 active extended inequalities** (incl. `P_6⊔K_2 ≤ H̄_1`, `C_7⊔K_2 ≰ H̄_1`, `H_8⊔K_2 ≰ H̄_1`, `H̄_1 ≰ C_5⊔C_5`, `C_7⊔C_5 ≰ H_8⊔P_6`, `C_7⊔P_6 ≰ H̄_1⊔C̄_7`, and exact fiber embeddings `3C_7 ≤ C_7^2`, `2C_7⊔H_8 ≤ C_7^2`, `2C_7 ≤ C_7⊠C̄_7`). Coupled nonlinear Vrana SLSQP and log-linear LP match identically across $\phi(C_7) \in [3.258841, 3.317667]$ — **none of the 30 inequalities tightens the base-9 envelope further.** |
| **Goal A2 — Candidate 1: Asymmetric Körner & Rényi-$\alpha$ Graph Entropy Duals** | **`PROVED` + `REFUTED`** | Proved **exact minimax collapse** for **all** $\alpha \in (0, \infty)$: $\max_{P\in\Delta} 2^{H_\alpha^{\mathrm{STAB}}(\overline{G}, P)} = \bar\chi_f(G)$ and $\max_{P\in\Delta} 2^{H_\alpha^{\mathrm{TH}}(\overline{G}, P)} = \vartheta(G)$ (independent of $\alpha$!). On non-VT $H_8$, uniform $U$ strictly separates downward (`2^H_TH(H̄_8, U) = 3.222667 < 3.301694`, `2^H_STAB(H̄_8, U) = 3.363586 < 3.5`). Geometric interpolation $E_{0.5}(C_7, U) = \sqrt{10.5} = 3.240370 < \Theta_{\mathrm{LB}}(C_{23})$ **violates $\boxtimes$-submultiplicativity on $C_7^2$** (`11.067972 > 10.5`, `+0.567974`). |
| **Goal A2 — Candidate 2: DSW Quantum Lovász $\tilde\vartheta$, SV Barrier & Rank-Constrained Lovász** | **`PROVED` + `REFUTED`** | Verified **Duan–Severini–Winter (2013)** Hermitian quantum Lovász $\tilde\vartheta(G)$ and strengthened $\tilde\vartheta^+(G)$ collapse identically to real $\vartheta(G)$ on all 14 Gate v9 graphs (`imag_part_norm = 0.0`, max gap `< 1e-6`). Proved the **Universal Singular-Value Block-Swamping Barrier Theorem** on $K_n \sqcup K_1$ ($\alpha=2$, e.g. $K_{20}\sqcup K_1$: `p=1 → 1.0500`, `p=0.1 → 1.7411`). Rank-constrained Lovász primal (lower bound on $\vartheta$) cleanly separates **Lovász umbrella dimensions**: **`C_7` attains $\vartheta(C_7) = 3.317667$ at $r = 3$, whereas non-VT `H_8` only attains $3.236074 < 3.301694$ at $r = 3$ and requires $r = 4$.** |
| **Goal B — Skewed $C_7^4 \boxtimes \overline{C_7}$ (`[19×5, 70×2]` & `\|I\| ≥ 233`)** | **`PROVED_IDENTITY` + `NO_F1C_KILL`** | Proved the **exact algebraic law** along $[a\times 5, b\times 2]$ ($b \ge a$) with $K = 2a + b$: **$\|I\| = 2K + a$ and $h_D = K + (1/r_0 - 3)a = K + 0.258841\,a \le \frac{K}{3r_0} = 1.086280\,K$**. Hence **every $[a\times 5, b\times 2]$ with $K \le 103$ is mathematically forbidden from beating `F1c` (`112.785315`)** — the minimal beating level is `K = 104` (`[34×5, 36×2]`, `|I|=242`, `h_D = 112.800586`). Independently verified **`23/23`** C++ witnesses (`0` edges), certified exact `CLARABEL` $h_D(m)$ (`tabu_from_h108_hd_h`: **`|I|=231, K=102, h_D=108.988700`**; `tabu_from_I232_I_I`: **`|I|=232, K=101, h_D=108.765223`**). All 6 exact `Z_7^2` quotient `HiGHS` MILPs (zero time limits) returned `≤ 196` (`Z7sq_wshift_a = 196`, `Z7sq_skew_b,d = 98`, `3` self-adjacent `= 0`). |

---

## 1. Goal A (Part 1) — Extended Disjoint-Union & Strong-Product Poset

### 1.1 Exact $(\alpha, \bar\chi)$ on 17 Strong Products (`HiGHS`, Zero Time Limits)
Maximal cliques of strong products are tiny (`25..108`), so exact maximal-clique set-cover MILPs solve $\bar\chi(G)$ in milliseconds:

| Product | $n$ | $\alpha$ | $\vartheta$ | `max_clq` | $\bar\chi$ exact | Product UB $\bar\chi(A)\bar\chi(B)$ | Note |
|---|---:|---:|---:|---:|---:|---:|---|
| `C_5^2` | `25` | `5` | `5.0000` | `25` | **`8`** | `9` | strict `< 9` |
| `C_7⊠C̄_7` | `49` | `7` | `7.0000` | `49` | **`11`** | `12` | strict `< 12` |
| **`H_8⊠C̄_7`** | `56` | **`6`** | `6.9663` | `63` | **`11`** | `12` | **`α=6 < 7=α(C_7⊠C̄_7)`!** |
| `C_7⊠C_5` | `35` | `7` | `7.4185` | `35` | **`11`** | `12` | strict `< 12` |
| `H_8⊠C_5` | `40` | `7` | `7.3828` | `45` | **`11`** | `12` | strict `< 12` |
| `H_1⊠C_5` | `45` | `4` | `4.6156` | `60` | **`8`** | `9` | strict `< 9` |
| `H_1⊠C_7` | `63` | `6` | `6.8483` | `84` | **`11`** | `12` | strict `< 12` |
| `H_1⊠H_8` | `72` | `6` | `6.8153` | `108` | **`11`** | `12` | strict `< 12` |
| `C̄_7^2` | `49` | `4` | `4.4517` | `49` | **`7`** | `9` | strict `< 9` |
| `C_7^2` | `49` | `10` | `11.0069` | `49` | **`14`** | `16` | strict `< 16` |
| `H_8^2` | `64` | `10` | `10.9012` | `81` | **`14`** | `16` | strict `< 16` |
| `H̄_1⊠C̄_7` | `63` | `9` | `9.1994` | `63` | **`14`** | `15` | strict `< 15` |
| `H̄_1⊠C_5` | `45` | `9` | `9.7495` | `45` | **`14`** | `15` | strict `< 15` |
| `H̄_1⊠C_7` | `63` | `13` | `14.4653` | `63` | **`18`** | `20` | strict `< 20` |
| `H̄_1⊠H_8` | `72` | `13` | `14.3957` | `81` | **`18`** | `20` | strict `< 20` |
| `H̄_1^2` | `81` | `18` | `19.0104` | `81` | **`23`** | `25` | strict `< 25` |
| `C_7⊠H_8` | `56` | `10` | `10.9539` | `63` | **`14`** | `16` | strict `< 16` |

*(Note: `C_5^2, C_7⊠C̄_7, H_8⊠C̄_7, C_7⊠C_5, H_8⊠C_5, H_1⊠C_5, H_1⊠C_7, H_1⊠H_8, C̄_7^2, H̄_1⊠C_5` had `alpha` freshly re-verified by `HiGHS` MILP; the other 7 reuse exact Chunk 12 `HiGHS` MILP values.)*

### 1.2 Key Disjoint-Union & Sum-vs-Product Decisions (Zero Time Limits)
- **Disproved (`NO`):** `C_7 ⊔ K_2 ≰ H̄_1` (`backtrack_no(302)`), `H_8 ⊔ K_2 ≰ H̄_1` (`backtrack_no(208)`), `H̄_1 ≰ C_5 ⊔ C_5` (`backtrack_no(12241)`), `C_7 ⊔ C_5 ≰ H_8 ⊔ P_6` (`backtrack_no(497665)`), `C_7 ⊔ P_6 ≰ H̄_1 ⊔ C̄_7` (`exact_kbar3_join_split`). *(All `results.json` pairs also list exact `α`, `ϑ`, `χ̄_f`, `χ̄` obstructions.)*
- **Proved (`YES`, explicit verified witnesses):** `P_6 ⊔ K_2 ≤ H̄_1` (`nodes=6`), `C_5 ⊔ K_2 ≤ H̄_1` (`nodes=8`), `C_5 ⊔ H_1 ≤ P_6 ⊔ C̄_7` (`chain_component_dominance`), plus 10 verified fiber embeddings into strong products: `2C_7 ≤ C_7⊠C̄_7`, `C_7⊔H_8 ≤ C_7⊠C̄_7`, `C_7⊔C_5 ≤ C_7⊠C̄_7`, `2H_8 ≤ H_8⊠C̄_7`, `3C_7 ≤ C_7^2`, `2C_7⊔C_5 ≤ C_7^2`, `2C_7⊔C̄_7 ≤ C_7^2`, `2C_7⊔H_8 ≤ C_7^2`, `2C_7 ≤ H_1⊠C_7`, `2C_7 ≤ C_7⊠C_5`.
- **Total active extended inequalities:** `30` (`13` disjoint-union/sum-vs-product + `17` strict product-vs-`K̄_m`).

### 1.3 Coupled Nonlinear Vrana Envelope (`φ(C_7) ∈ [3.258841, 3.317667]`)
Across all 6 slices (`3.258841, 3.27, 3.29, 3.30, 3.31, 3.317667`), the **coupled nonlinear SLSQP** (enforcing all 30 extended inequalities directly) matches the **log-linear exact LP** identically:
- `φ(H_1) ∈ [2.0000, 2.2500]`, `φ(C̄_7) ∈ [7/φ(C_7), 2.3333]` (`[2.1480, 2.3333]` at $\Theta_{\mathrm{LB}}$), `φ(C_5) ∈ [2.2361, 2.5000]`, `φ(H_8) ∈ [3.1623, φ(C_7)]`, `φ(H̄_1) ∈ [4.2426, 4.5000]`, `φ(K_1) ∈ [9.0000, 10.1250]`.
- **Why no new tightening?** Each new `YES` inequality is slack on the entire feasible box (e.g., `2C_7 ≤ C_7⊠C̄_7` only forces `φ(C̄_7) ≥ 2`, `3C_7 ≤ C_7^2` only forces `φ(C_7) ≥ 3`, `P_6⊔K_2 ≤ H̄_1` only forces `φ(H̄_1) ≥ 4`, `C_7^2 ≤ K̄_14` only forces `φ(C_7) ≤ √14 = 3.7417 > 3.5`, `H̄_1^2 ≤ K̄_23` only forces `φ(H̄_1) ≤ √23 = 4.7958 > 4.5`).

---

## 2. Goal A (Part 2) — Two New Asymptotic-Spectrum Candidates (14-Graph Screen)

### 2.1 Candidate 1 — Asymmetric Körner & Rényi-$\alpha$ Graph Entropy Duals
- **Exact minimax collapse (`PROVED`):**
  - Over `STAB`: $\max_{P\in\Delta} 2^{H^{\mathrm{STAB}}(\overline{G}, P)} = \min_{b\in\mathrm{STAB}(\overline{G})} \max_v 1/b_v = \bar\chi_f(G)$.
  - Over `TH`: $\max_{P\in\Delta} 2^{H^{\mathrm{TH}}(\overline{G}, P)} = \min_{b\in\mathrm{TH}(\overline{G})} \max_v 1/b_v = \vartheta(G)$ (exact anti-blocking polarity).
  - **Rényi-$\alpha$ invariance:** For every $\alpha \in (0, \infty)$ and convex corner $\mathcal{C} \in \{\mathrm{STAB}, \mathrm{QSTAB}, \mathrm{TH}\}$, $\max_{P\in\Delta} 2^{H_\alpha^{\mathcal{C}}(\overline{G}, P)} = \min_{b\in\mathcal{C}(\overline{G})} \max_v 1/b_v$ is independent of $\alpha$.
- **Geometric Körner interpolation $E_{0.5}(G, U) = 2^{\frac{1}{2}(H(U)-H(G,U))+\frac{1}{2}H(\overline{G},U)}$:**
  - `C_7`: **`3.240370 = √10.5 < 3.258841 = Θ_LB(C_23)`**.
  - `C_7^2`: **`11.067972 = √122.5 > 10.5 = E_{0.5}(C_7)^2` (`+0.567974` violation of $\boxtimes$-submultiplicativity)**.

| Graph | $n$ | $\vartheta$ | $\bar\chi_f$ | `2^H_STAB(Ḡ,U)` | `2^H_TH(Ḡ,U)` | `Rényi α=0.75` | `Rényi α=2.0` | `Rényi α=4.0` | `δ_K^STAB` (bits) | `E_0.5(G,U)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K_2` | `2` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `0.000000` | `1.000000` |
| `P_6` | `6` | `3.000000` | `3.000000` | `3.000000` | `3.000000` | `3.000001` | `3.000000` | `3.000000` | `0.000000` | `3.000000` |
| `C_5` | `5` | `2.236068` | `2.500000` | `2.500000` | `2.236068` | `2.236068` | `2.236068` | `2.236068` | `0.321928` | `2.236068` |
| `C_7` | `7` | `3.317667` | `3.500000` | `3.500000` | `3.317667` | `3.317667` | `3.317666` | `3.317667` | `0.222392` | **`3.240370`** |
| `C̄_7` | `7` | `2.109916` | `2.333333` | `2.333333` | `2.109916` | `2.109916` | `2.109916` | `2.109916` | `0.222392` | `2.160247` |
| `C_5^2` | `25` | `5.000000` | `6.250000` | `6.250000` | `5.000000` | `5.000000` | `5.000000` | `5.000000` | `0.321928` | `5.590170` |
| `C_7^2` | `49` | `11.006916` | `12.250000` | `12.250000` | `11.006916` | `11.006916` | `11.006916` | `11.006916` | `0.292782` | **`11.067972`** |
| `C_7⊠C̄_7` | `49` | `7.000000` | `8.166667` | `8.166667` | `7.000000` | `7.000000` | `7.000000` | `7.000000` | `0.222392` | `7.560864` |
| `H_1` | `9` | `2.064178` | `2.250000` | `2.250000` | `2.064178` | `2.064178` | `2.064178` | `2.064178` | `0.169925` | `2.121320` |
| `H̄_1` | `9` | `4.360090` | `4.500000` | `4.500000` | `4.360089` | `4.360090` | `4.360089` | `4.360089` | `0.169925` | `4.242641` |
| **`H_8`** | `8` | `3.301694` | `3.500000` | **`3.363586`** | **`3.222667`** | **`3.191046`** | **`3.245699`** | **`3.252672`** | `0.172599` | `3.168282` |
| `K_1` | `81` | `9.000000` | `10.125000` | `10.125000` | `9.000000` | `9.000000` | `9.000000` | `9.000000` | `0.169925` | `9.545942` |
| `G_27` | `27` | `9.000000` | `9.000000` | `9.000000` | `9.000000` | `9.000000` | `9.000000` | `9.000000` | `0.584963` | `7.348469` |
| `C_13` | `13` | `6.404169` | `6.500000` | `6.500000` | `6.404168` | `6.404169` | `6.404168` | `6.404167` | `0.115477` | `6.244998` |

*(Gate 1 on $\overline{K_2}, \overline{K_3}$: both `2^H_TH(Ḡ,U)` and `2^H_STAB(Ḡ,U)` equal `2.000000` and `3.000000` exact.)*

### 2.2 Candidate 2 — DSW Quantum Lovász $\tilde\vartheta$, SV Barrier, & Rank-Constrained Lovász
- **DSW quantum Lovász $\tilde\vartheta(G)$ & $\tilde\vartheta^+(G)$:** Collapse identically to classical real $\vartheta(G)$ on **all 14 Gate v9 graphs** (`imag_part_norm = 0.0`, max `|tilde{vartheta} - vartheta| < 1e-6`; Gate 1: `K̄_2 = 2.000000`, `K̄_3 = 3.000000`). Averaging $(M + M^T)/2$ removes the imaginary part while preserving $M \succeq J$, $\operatorname{diag}(M)=\lambda$, and $M_{\overline{E}}=0$.
- **Universal Singular-Value Block-Swamping Barrier Theorem (`PROVED`):** For any $\Phi(G) = \inf_{M\text{ fits }G} (\sum_i f(\sigma_i)) / (\sup_i g(\sigma_i))$ with $f(0)=0$ and $f(1) < g(1)$, taking $M = J_n \oplus [1]$ on $K_n \sqcup K_1$ ($\alpha = 2$) yields $\Phi \le 1 + f(1)/f(n) < 2$ (witness $K_{20}\sqcup K_1$: `p=0.1 → 1.7411`, `p=0.25 → 1.4729`, `p=0.5 → 1.2236`, `p=1.0 → 1.0500`, `p=2.0 → 1.0025`). Only $p = 0$ (Haemers rank) resists block-swamping.
- **Minimum nuclear-norm fit** equals $n$ (`I_n`) on every graph; **Lovász $B$-matrix nuclear/op ratio** equals `1/λ_max(B)` (= $\vartheta(\overline{G})$ on VT graphs, e.g. `G_27: 3.0`, `C_7: 2.109916`, `H_8: 2.258717`).
- **Rank-constrained Lovász primal** ($\max \mathbf{1}^T (V^T V)\mathbf{1}$ s.t. $\operatorname{tr}(V^T V)=1$, $(V^T V)_E=0$, $\operatorname{rank}(V)\le r$, **lower** bound on $\vartheta(G)$):
  - `C_5`: `r=2 → 2.000000`, **`r=3 → 2.236068 (= √5)`**, `r=4 → 2.236068`
  - `C_7`: `r=2 → 3.000000`, **`r=3 → 3.317667 (= ϑ(C_7))`**, `r=4 → 3.317667`
  - `H_8`: `r=2 → 3.000000`, **`r=3 → 3.236074 (< 3.301694)`**, **`r=4 → 3.301694 (= ϑ(H_8))`** *(requires 4D umbrella, unlike `C_7`!)*
  - `C̄_7`: `r=2 → infeasible` (contains $K_3$), `r=3 → 2.000000`, `r=4 → 2.000000` *(SLSQP stayed in the $K_2$ basin across 6 random starts; full $\vartheta(\overline{C_7}) = 2.109916$ requires a higher-dim or better-initialized orthogonal rep).*

---

## 3. Goal B — Skewed $C_7^4 \boxtimes \overline{C_7}$ (`[19×5, 70×2]` & `|I| ≥ 233`)

### 3.1 Exact Algebraic Law Along `[a×5, b×2]` (`PROVED`)
For any $5$-fold profile $m = [a,a,a,a,a,b,b]$ ($b \ge a$) with common $K_3$-sum $K := 2a + b \le \alpha(C_7^4) \le 115$:
$$|I| = 2K + a, \qquad h_D([a\times 5, b\times 2]) = b + \left(\frac{1}{r_0}-1\right)a = K + \left(\frac{1}{r_0}-3\right)a = K + 0.2588407547\,a \le \frac{K}{3r_0} = 1.0862802516\,K.$$
- **Exact consequence:** **No $[a\times 5, b\times 2]$ profile with $K \le 103$ can ever beat `F1c` (`112.785315`)** (`K=102 ⇒ h_D ≤ 110.800586`; `K=103 ⇒ h_D ≤ 111.800586`). The minimum beating level is **`K = 104`** (`[34×5, 36×2]`, `|I|=242`, `h_D = 112.800586 > 112.785315`).
- At `K = 108` (`α(d4_M108)`): **`[19×5, 70×2]`** (`|I|=235`, `h_D = 112.917976`, `lhs = 1.001176`, `y* = [0.40624, 0.52657, 0.39321, 0.52657, 0.40624, 0.5, 0.5]`); **`[20×5, 68×2]`** (`|I|=236`, `h_D = 113.176817`, `lhs = 1.003471`).

### 3.2 Structural Diagnosis & Certified C++ Search (`23/23` Verified `0` Edges)
1. **Why distinct `M108`-pair runs hit exact `216`:** In [goal_b_c74_cb7.cpp](goal_b_c74_cb7.cpp), all 4 skewed `M108 + shift` pair seeds (`b=68..70`, `c=8..25`, `free_pool=142..186`) snapped straight into the `M108` basin at exact **`|I| = 216 = 2 × 108`** (e.g. `pair_b2_b70_1970`: `[19,17,19,8,17,70,66]`).
2. **Why uncorrelated non-`M108` pairs collapsed:** In [goal_b_push_233.cpp](goal_b_push_233.cpp) (LNS ruin-and-recreate), initializing `(F_5, F_6)` from two uncorrelated SA-generated `103..104`-ISs (`c ≈ 0`) allowed `m_0, m_4 ≈ 20..22`, while **`m_1, m_2, m_3` collapsed to `[4, 4, 7]`** (`|I|=193..202`), because `R(F_5 ∪ F_6)` is tiny and disconnected.
3. **Top certified witnesses** (independent Python `0`-edge check on `23/23` witnesses; `CLARABEL` residuals `min_eig ≥ -1.7e-8`, `sum_y_cap_slack ≥ -1.1e-8`):

| Tag | `\|I\|` | Canonical `m` | `K = 2a+b` | `h_D(m)` | `lhs_at_r0` | `max_r0` | `min_eig` |
|---|---:|---|---:|---:|---:|---:|---:|
| **`tabu_from_h108_hd_h`** | `231` | **`[27,27,27,27,27,48,48]`** | `102` | **`108.988700`** | `0.966338` | `0.310166` | `+4.3e-12` |
| **`tabu_from_I232_I_I`** | **`232`** | **`[30,30,30,30,30,41,41]`** | `101` | `108.765223` | `0.964356` | `0.310469` | `+2.9e-9` |
| `tabu_from_b50_hd_h` | `230` | `[26,26,26,26,26,50,50]` | `102` | `108.729860` | `0.964043` | `0.310365` | `-1.2e-10` |
| `pair_b3_b70_1970_I` | `216` | `[12,16,66,66,20,14,22]` | `108` | `108.000003` | `0.957571` | — | `-1.7e-8` |

*(Both `[27×5, 48×2]` and `[30×5, 41×2]` also remained locked across 8×320,000 steps of `K_3`/`a`-gradient SA in [goal_b_gradient_push.cpp](goal_b_gradient_push.cpp).)*

### 3.3 Exact `Z_7^2` Quotient `HiGHS` MILPs (Zero Time Limits)
| Label | Generators (on `Z_7^4`) | `w`-shift gen | Orbits | Edges | Forbidden | Exact `max \|I\|` | `m` | Time |
|---|---|---|---:|---:|---:|---:|---|---:|
| `Z7sq_skew_a` | `(1,2,3,0), (0,1,2,3)` | `None` | `343` | `0` | `343` | **`0`** | `[0,0,0,0,0,0,0]` | `0.069 s` |
| `Z7sq_skew_b` | `(1,2,4,0), (0,1,3,5)` | `None` | `343` | `41,846` | `0` | **`98`** | `[49,0,0,0,0,0,49]` | `0.330 s` |
| `Z7sq_skew_c` | `(1,1,2,3), (0,1,3,4)` | `None` | `343` | `0` | `343` | **`0`** | `[0,0,0,0,0,0,0]` | `0.072 s` |
| `Z7sq_skew_d` | `(1,2,0,3), (0,0,1,2)` | `None` | `343` | `41,846` | `0` | **`98`** | `[49,0,0,0,0,0,49]` | `0.326 s` |
| **`Z7sq_wshift_a`** | `(1,2,3,4), (0,1,2,3)` | `(1,3,2,4,1)` | `343` | `43,218` | `0` | **`196`** | `[28,28,28,28,28,28,28]` | `31.647 s` |
| `Z7sq_wshift_b` | `(1,2,3,0), (0,1,2,3)` | `(1,1,2,3,1)` | `343` | `0` | `343` | **`0`** | `[0,0,0,0,0,0,0]` | `0.075 s` |

- **Status:** `[19×5, 70×2]`, `[20×5, 68×2]`, and `|I| ≥ 233` remain **open (no F1c kill)**. Reaching `h_D > 112.785315` requires either finding a `K = 104+` non-`M108` packing (e.g., `[34×5, 36×2]` = `242`) or discovering a correlated pair `(F_5, F_6)` with `K = 108` and large connected `R(F_5 ∪ F_6)`.
