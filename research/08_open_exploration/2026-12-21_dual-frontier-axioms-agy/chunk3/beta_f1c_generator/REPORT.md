# Team `Beta-F1c-Generator` — Chunk 3 Report

**Program:** Beta (Species 2 — Constructive Pullback + Kronecker Closure of `F1c-Actual` & Non-Decree Generators)  
**Deliverables:** [script.py](script.py) (`43.52 s`, Python 3.15, exit `0`, **zero warnings under `-W error`**) · [results.json](results.json)  
**Calibration Anchors:** $\Theta_{\mathrm{LB}}(C_7) = 3.2588407547461085$ (`C23`), $\vartheta(C_7) = 3.3176672104$, $\vartheta(\overline{C_7}) = 2.1099162676$, $\sqrt{5} = 2.2360679775$, $\vartheta(H_8) = 3.3016943763$, `r_0` thresholds: $1/\vartheta(C_7) = 0.301417$, $1/\vartheta(H_8) = 0.302875$, $1/\Theta_{\mathrm{LB}}(C_7) = 0.306858$.

---

## Executive Verdict Matrix

| Question | Verdict | Core Result |
|---|---|---|
| **Exact polarity & adjoint calibration** (`TH` baseline) | **`PROVED` + `EXACT_NUMERICAL`** | All 5 graphs (`K_2, P_3, C_5, C_7, Cbar_7`) satisfy $D_{\mathrm{TH}}(G) = \operatorname{TH}(\overline{G}) = \operatorname{TH}(G)^\circ$ to $\le 4\times 10^{-8}$; all 7 co-homomorphism pullback/pushforward adjoint checks pass (`adj_err < 1e-12`). Calibration at `r_0 = 0.301000 < 1/vartheta(C_7)` yields **`0` escape points, `0` `STAB°` violations, `0` polarity violations**. |
| **`F1c` with unshrunk complement** (`D(Cbar_7) = TH(C_7)`) | **`REFUTED`** | Immediately killed for every $r_0 > 0.301417$ by `STAB(C_7 ⊠ Cbar_7)°` violation on the diagonal IS $I_7 = \{(i,i)\}$ (`r_0 * vartheta(C_7) > 1`: `1.001935` at `0.3020`, `1.003594` at `0.3025`, `1.015206` at `0.3060`), and for every $r_0 > 0.302875$ by `C_7 ⊠ Hbar_8` (`r_0 * vartheta(H_8) > 1`). |
| **`F1c` with dynamically shrunk polar complement** (`D(Gbar) = TH(G) ∩ C_G`) | **`EXACT_NUMERICAL` (survives all finite $k \le 2$ tests; circular for all-$k$ $\Theta(C_7)$!)** | **Exact theorem proved for $C_7 \boxtimes \overline{C_7}$:** $D(C_7) \otimes D(\overline{C_7}) \subseteq \operatorname{STAB}(C_7 \boxtimes \overline{C_7})^\circ$ holds for **all** $r_0 \in (0, 1/3]$. Across all `105` $\mathcal{P}_{\min}$ co-homomorphisms + `16` product/disjoint morphisms + `16` pairwise MILP+SDP product audits (including `H_8 ⊠ Hbar_8`'s `I_9`!), **0 contradictions** occur anywhere in `r_0 ∈ (0.301417, 0.306858]` and Gate v9+ clears **`45/45`**. **Critical caveat:** proving soundness on $C_7^{\boxtimes k}$ for all $k \ge 1$ (`(r_0 1_7)^⊗k ∈ STAB(C_7^{⊠k})°`) is **literally equivalent** to the open problem $\Theta(C_7) \le 1/r_0$. |
| **All-graph, non-decree generators** (`G1a, G1b, G2, G4`) | **`REFUTED` (no winning non-decree generator)** | `G1a` (`TH'`) and `G1b` (`TH^+`) pass `44/45` (fail only `beats_vartheta_C7`). Universal multiplicative $\ell_p$ corner `G2` (`||x||_p <= alpha(G)^{1/p}`) is analytically refuted by `p_crit`: `G_27 (1.3691) > Petbar (1.1610) > C_5 (1.1386) > C_7 (1.1348)` — **always cuts `C_5` before `C_7`**. Direct single-template pullbacks `G4` fail `sound_C_5` (`T=C_5`), `submult_C7^2` (`T=C_7`), or `beats_vartheta_C7` (`T=H_8`). |

---

## 1. Exact Polarity & Adjoint Convention (`Phase 0`)

Using the unambiguous anti-blocking dual-corner pair $(D(G), K(G))$ with $K(G) = D(G)^\circ$:
- **Dual corner** $D(G)$: $\operatorname{STAB}(\overline{G}) \subseteq D(G) \subseteq \operatorname{STAB}(G)^\circ = \operatorname{QSTAB}(\overline{G})$, closed under Kronecker products $D(G) \otimes D(H) \subseteq D(G \boxtimes H)$, and pulled back by co-homomorphisms $f: H \le G$ ($f \in \operatorname{Hom}(\overline{H}, \overline{G})$) via $f^*(D(G)) \subseteq D(H)$.
- **Primal corner** $K(G) = D(G)^\circ$: $\operatorname{STAB}(G) \subseteq K(G) \subseteq \operatorname{QSTAB}(G)$, pushed forward via $f_*(K(H)) \subseteq K(G)$, giving $\varphi(G) = \max_{x \in K(G)} \mathbf{1}^T x = \min\{t : \frac{1}{t}\mathbf{1}_V \in D(G)\}$.
- **Baseline Lovász realization:** $D_{\mathrm{TH}}(G) = \operatorname{TH}(\overline{G})$, $K_{\mathrm{TH}}(G) = \operatorname{TH}(G)$.
- **Labeling fix caught by `r_0 = 0.3010` calibration:** For self-complementary $C_5$, `adj_comp(C_5)` is the pentagram `(0,2,4,1,3)`, requiring the exact isomorphism $\sigma(i) = 2i \bmod 5$ (inverse $3j \bmod 5$) when converting vectors between `adj_comp(C_5)` and `C_5` coordinates. Without $\sigma$, pushforward along $\overline{C_7} \le C_5$ produced a spurious `TH(Cbar_5)` escape even at $r_0 = 0.3010$. With $\sigma$, **`r_0 = 0.3010` and `r_0 = 0.301417` both give `0` escape points and `0` violations**.
- **Exact `C_7 ⊠ Cbar_7` diagonal verification:** All 7 shifted diagonals $\{(i, (i+s) \bmod 7)\}$ are independent sets of size 7 in $C_7 \boxtimes \overline{C_7}$, with $\alpha(C_7 \boxtimes \overline{C_7}) = 7$ and Lovász pairing $\sum_{i=0}^6 (1/\vartheta(C_7))(\vartheta(C_7)/7) = 1.0000000000$ (`max_IS_lov = 1.0000000000`).

---

## 2. Exact Constructive Closure of `F1c-Actual` Across `r_0` (`Phase 1`)

Seed: $r_0 \mathbf{1}_7 \in D(C_7)$ (plus $\operatorname{TH}(\overline{C_7})$), propagated across all **105 verified $\mathcal{P}_{\min}$ co-homomorphisms** plus **16 exact product/disjoint-union morphisms** ($K_2 \boxtimes C_7 \le C_7$, slices, composed $H_8 \le K_2 \boxtimes C_7$, $K_2 \boxtimes C_7 \le C_9$, $\overline{C_7} \le \overline{C_7} \sqcup K_1$), both pullbacks $f^*$ and pushforwards $f_*$, polarity caps, and Kronecker products on $C_5^2, C_7^2, C_7 \boxtimes \overline{C_7}, C_5 \boxtimes C_7, C_5 \boxtimes \overline{C_7}, K_2 \boxtimes C_7$.

### 2.1 Unshrunk vs. Dynamically Shrunk Polar Closure Phase Transition

| `r_0` | `1/r_0` | Unshrunk first `STAB°` violation | Shrunk `iters` | Shrunk `stab` / `pair` viol | Shrunk Gate v9+ | Escape set `P_G` (beyond `TH`) |
|---:|---:|---|---:|:---:|:---:|---|
| `0.301000` | `3.322259` | none (calibration ok) | `1` | `0 / 0` | `45/45` | `{}` |
| `0.301417` | `3.317667` | none ($1/\vartheta(C_7)$) | `1` | `0 / 0` | `45/45` | `{}` |
| `0.302000` | `3.311258` | `C_7xCbar_7` (`1.001935`) | `2` | `0 / 0` | **`45/45`** | `C_7, C_7^2, C_5xC_7, K_2xC_7` |
| `0.302500` | `3.305785` | `C_7xCbar_7` (`1.003594`) | `2` | `0 / 0` | **`45/45`** | `C_7, C_7^2, C_5xC_7, K_2xC_7` |
| `0.302875` | `3.301694` | `C_7xCbar_7` (`1.004838`) | `2` | `0 / 0` | **`45/45`** | `C_7, C_7^2, C_5xC_7, K_2xC_7` |
| `0.304000` | `3.289474` | `C_7xCbar_7` (`1.008571`) | `2` | `0 / 0` | **`45/45`** | `C_7, H_8, C_7^2, C_5xC_7, K_2xC_7` |
| `0.306000` | `3.267974` | `C_7xCbar_7` (`1.015206`) | `2` | `0 / 0` | **`45/45`** | `C_7, H_8, C_7^2, C_5xC_7, K_2xC_7` |
| `0.306858` | `3.258841` | `C_7xCbar_7` (`1.018051`) | `2` | `0 / 0` | **`45/45`** | `C_7, H_8, C_7^2, C_5xC_7, K_2xC_7` |
| `0.308000` | `3.246753` | `C_7xCbar_7` (`1.021842`) | `2` | `0 / 0` | **`43/45`** | Fails `sound_C_7` (`3.24675 < 3.25884`) & `sound_C_7^2` |

*(No pushforward along any $\overline{C_7} \le H$ escapes $\operatorname{TH}$ anywhere in the sweep — including $\overline{C_7} \le C_5$ after the exact `Cbar_5 → C_5` permutation fix! The only escaping pullbacks from $C_7$ are `K_2 ⊠ C_7 <= C_7` for $r_0 > 0.301417$ and `H_8 <= C_7` for $r_0 > 0.302875$.)*

### 2.2 Exact `C_7 ⊠ Cbar_7` Survival Theorem (`PROVED` via Exhaustive DFS + SDP)

**Theorem.** *Let $D(C_7) = \operatorname{conv}(\operatorname{TH}(\overline{C_7}) \cup \{r_0 \mathbf{1}_7\})^\downarrow$ and $D(\overline{C_7}) = D(C_7)^\circ = \operatorname{TH}(C_7) \cap \{y \ge 0 : \mathbf{1}^T y \le 1/r_0\}$. Then for every $r_0 \in (0, 1/3]$,*
$$D(C_7) \otimes D(\overline{C_7}) \subseteq \operatorname{STAB}(C_7 \boxtimes \overline{C_7})^\circ.$$

*Proof.* By bilinearity, check extreme points $(p, q)$ of $D(C_7) \times D(\overline{C_7})$.
- If $p \in \operatorname{TH}(\overline{C_7})$, then $p \otimes q \in \operatorname{TH}(\overline{C_7}) \otimes \operatorname{TH}(C_7) \subseteq \operatorname{TH}(\overline{C_7 \boxtimes \overline{C_7}}) \subseteq \operatorname{STAB}(C_7 \boxtimes \overline{C_7})^\circ$.
- If $p = r_0 \mathbf{1}_7$, exact DFS (`4,954` nodes) classifies all `48` canonical column-multiplicity vectors $m_v = |\{u : (u,v) \in I\}|$ of $I \in \operatorname{IS}(C_7 \boxtimes \overline{C_7})$ into **8 Pareto-maximal $D_7$-orbits**:
  - `m = (1,1,1,1,1,1,1)` (`sum = 7`): $r_0 m^T q = r_0 \mathbf{1}^T q \le 1$ by definition of $D(\overline{C_7})$ (without cap: $h_{\mathrm{TH}(C_7)} = \vartheta(C_7) = 3.317667$, `max_r0 = 0.301417`).
  - All other 7 Pareto-maximal vectors — `(0,0,0,0,0,3,3)`, `(0,0,1,1,1,2,1)`, `(0,0,0,1,1,2,2)`, `(0,0,1,1,0,2,2)`, `(0,0,0,1,2,2,1)`, `(0,1,1,0,1,2,1)`, `(0,0,0,0,1,3,2)` (`sum = 6`) — all have exact **$h_{\mathrm{TH}(C_7)}(m) = 3.000000$**, so $r_0 m^T q \le 3 r_0 \le 1$ for all $r_0 \le 1/3$. $\square$

### 2.3 Exact `H_8 ⊠ Hbar_8` (`I_9`) & 16-Pair Product Audit (`Phase 1d–1e`)

Every single tested strong product pairing $(r_0 \mathbf{1}_{n_s}) \otimes D(B)$ clears the entire window $r_0 \in (0.301417, 0.306858]$ (requiring complement shrinking **only** on $\overline{C_7}$ and $\overline{H_8}$):

| Product Pair | `max m·y` (unshrunk) | `max r_0` (unshrunk) | `sum(m)` | Worst `m` | Note |
|---|---:|---:|---:|---|---|
| **`C_7 ⊠ Cbar_7`** | `3.317667` | **`0.301417`** | `7` | `[1,1,1,1,1,1,1]` | Shrunk to `1.000000` (exact theorem up to `1/3`) |
| **`C_7 ⊠ Hbar_8`** | `3.301694` | **`0.302875`** | `8` | `[1,1,1,1,1,1,1,1]` | Shrunk automatically via `H_8 <= C_7` |
| **`H_8 ⊠ Hbar_8`** (diag `m_8`) | `3.301694` | **`0.302875`** | `8` | `[1,1,1,1,1,1,1,1]` | Shrunk to `1.000000` |
| **`H_8 ⊠ Hbar_8`** (exact `I_9`!) | `3.000000` | **`0.333333`** | `9` | `[0,1,2,0,0,3,3,0]` | `r_0·h_shrunk(m_9) = 0.920574` at `0.306858` |
| **`C_7 ⊠ Petbar`** | `3.236068` | **`0.309017`** | `7` | `[1,1,1,0,0,1,1,0,2,0]` | Exact $1+\sqrt{5}$ ($r_0 = (\sqrt{5}-1)/4$) |
| **`C_7 ⊠ Pet`** | `3.216621` | `0.310885` | `12` | `[1,1,2,2,1,1,1,1,1,1]` | Safe with margin |
| **`C_7 ⊠ C_5` / `H_8 ⊠ C_5` / `H_8 ⊠ Petbar`** | `3.196558` | `0.312837` | `7` | `[1,2,1,1,2]` | Safe with margin |
| **`C_7 ⊠ C_7`** | `3.083872` | `0.324268` | `10` | `[1,1,2,1,2,1,2]` | Safe (`I_10` itself: $10 r_0^2 \le 1 \iff r_0 \le 0.316228$) |
| **`C_7 ⊠ C_9`** | `3.046520` | `0.328243` | `13` | `[1,2,1,2,1,2,1,1,2]` | Safe with margin |
| **`C_7 ⊠ {P_6, C_4, Cbar_9, H_8}`, `H_8 ⊠ {Cbar_7, P_6, Cbar_9}`** | `3.000000` | `0.333333` | `3–6` | e.g. `[0,0,0,0,0,3]` | Exact `max_r0 = 1/3` |

---

## 3. All-Graph, Non-Decree Generators Through 45-Check Gate v9+ (`Phase 2`)

| Generator (Zero Hardcoded Scalar Decree) | `C_7` | `Cbar_7` | `H_8` | `C_5` | Gate v9+ | First Failure |
|---|---:|---:|---:|---:|:---:|---|
| **`G1a` Schrijver $\operatorname{TH}'(G)$** | `3.31767` | `2.10992` | `3.30169` | `2.23607` | `44/45` | `beats_vartheta_C7` |
| **`G1b` Szegedy $\operatorname{TH}^+(G) = \operatorname{TH}'(\overline{G})^\circ$** | `3.31767` | `2.10992` | `3.30169` | `2.23607` | `44/45` | `beats_vartheta_C7` |
| **`G2` $\operatorname{TH}(G) \cap \{\|x\|_p \le \alpha(G)^{1/p}\}$ (`p=1.13`)** | `3.30716` | `2.10992` | `3.30169` | `2.22234` | `37/45` | `sound_C_5` (`2.22234 < 2.23607`) |
| **`G2` (`p=1.08` / `p=1.05`)** | `3.19432` / `3.12352` | `2.10992` | `3.22285` / `3.14193` | `2.14046` / `2.08920` | `34/45` / `33/45` | `sound_C_5` |
| **`G4` Template `T = C_5` (`r=0.4550`, direct)** | `3.31767` | `2.10992` | `3.30169` | `2.19780` | `41/45` | `sound_C_5` |
| **`G4` Template `T = C_7` (`r=0.3025`, direct)** | `3.30579` | `2.11750` | `3.30169` | `2.23607` | `44/45` | `submult_C7^2` (`11.00692 > 10.92822`) |
| **`G4` Template `T = C_7` (`r=0.3060`, direct)** | `3.26797` | `2.14200` | `3.26797` | `2.23607` | `44/45` | `submult_C7^2` (`11.00692 > 10.67965`) |
| **`G4` Template `T = H_8` (`r=0.3040`, direct)** | `3.31767` | `2.10992` | `3.28947` | `2.23607` | `44/45` | `beats_vartheta_C7` |

**Exact analytic `p_crit` ordering for `G2` (and entropy/KL-ratio corners):**  
$p_{\mathrm{crit}}(G) = \frac{\log(n/\alpha(G))}{\log(n/\vartheta(G))}$ satisfies  
`G_27 (1.369070) > Petbar (1.160964) > C_5 (1.138647) > C_7 (1.134802) > C_9 (1.118938) > H_8 (1.108274) > C_13 (1.092076) > K_2⊠C_7 (1.069905) > C_7^2 (1.064246) > Cbar_7 (1.044612) > Cbar_9 (1.021450)`.  
Hence **no** $p > 1$ can cut $C_7$ below $\vartheta(C_7)$ without first cutting `C_5` below $\sqrt{5}$ (and `Petbar`, `G_27`).

---

## 4. Bottom-Line Scientific Diagnosis

1. **`F1c` cannot be killed by any finite `P_min` co-homomorphism or `k <= 2` strong-product axiom** once the complement corners $D(\overline{C_7})$ (for $r_0 > 0.301417$) and $D(\overline{H_8})$ (for $r_0 > 0.302875$) are dynamically shrunk to $\operatorname{TH}(G) \cap \{\mathbf{1}^T y \le 1/r_0\}$: it achieves **exact `45/45`**, **`0` `STAB°` violations**, **`0` polarity violations**, and a **proved** $D(C_7) \otimes D(\overline{C_7}) \subseteq \operatorname{STAB}(C_7 \boxtimes \overline{C_7})^\circ$ theorem up to $r_0 = 1/3$.
2. **Yet `F1c`'s constructive closure is NOT a non-decree proof of $\Theta(C_7) \le 1/r_0$:** its soundness on $C_7^{\boxtimes k}$ (`(r_0 1_7)^⊗k ∈ STAB(C_7^{⊠k})°`) is **literally** $\alpha(C_7^{\boxtimes k}) \le r_0^{-k}$ for all $k \ge 1$ — i.e., the open problem itself.
3. **Every tested genuinely all-graph, non-decree generator (`TH'`, `TH^+`, multiplicative $\ell_p$ / entropy `TH`, and non-$C_7$ templates) fails Gate v9+.** Closing the gap requires either (a) a universal (template-free) operator placing $r_0 \mathbf{1}_7 \in D(C_7)$ without hurting `C_5` or `Petbar`, or (b) a direct all-$k$ proof that $r_0^k \mathbf{1}_{7^k} \in \operatorname{STAB}(C_7^{\boxtimes k})^\circ$ (e.g., an algebraic/spectral bound strictly below $\vartheta(C_7)$ on $C_7^{\boxtimes k}$).
