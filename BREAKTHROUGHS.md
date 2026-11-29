# Canonical Breakthrough & Record Log ($\Theta(C_7)$)

This log is the canonical chronological record of verified breakthroughs, finite-power witnesses, and universal obstruction theorems for the Shannon capacity of $C_7$ ($\Theta(C_7)$) and its complement ($\Theta(\overline{C_7})$).

All entries strictly preserve **three-tier epistemic stratification**:
- **Tier I — Pure-Kernel Lean 4 Certified:** Proven inside Lean `v4.32.2` / Mathlib `v4.32.2` with axioms strictly $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$ (`0` `sorry`, `0` `native_decide`, `0` `partial`).
- **Tier II — Zero-Float Exact-Integer Verified:** Verified by standalone deterministic C++17 / Python exact integer checks (explicit witness or exhaustive integer solver), pending Lean kernel formalization.
- **Tier III — Analytic & Structural Obstruction Theorems:** Rigorous no-go results and exact empirical collapses explaining why candidate relaxations stall.

---

## 1. Current Asymptotic Frontier

| Target | Lower Bound (Tier I Lean 4) | Upper Bound (Tier I Lean 4) | Corridor Width | Prior Literature Comparison |
|---|---|---|---|---|
| **$\Theta(C_7)$** | **`3258838151461088 / 10^15`** (`3.258838151461088`, `d = 660`, `W2BLower.lean`) | **$\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$** (`< 3317667207395 / 10^12`, `LovaszC7.lean` / `CubicBounds.lean`) | `~0.05882906` | `+0.00097218` over Polak–Schrijver (`367^(1/5)`); beats BPZ v2 (`3.258828`) & Tandon (`3.258833`) |
| **$\Theta(\overline{C_7})$** | **`2036581869953041 / 10^15`** (`2.036581869953041`, `d = 140`, `ComplementLower.lean`) | **$1 + \sec(\pi/7)$** (`~2.109916264175`, `LovaszC7.lean`) | `~0.07333439` | Strictly beats Bohman–Holzman (`17^(1/4) ≈ 2.030543`) |

---

## 2. Chronological Asymptotic Milestones (`Theta(C_7)` & `Theta(C_7^c)`)

| Milestone / Stage | Date / Track | Bound / Advance | Dimension $d$ | Gain vs Preceding Record | Verification & Source |
|---|---|---:|---:|---:|---|
| Polak–Schrijver (2019) | Baseline (`SmallPowers.lean`) | `3.257865966783660` (`367^(1/5)`) | `5` | Baseline | Tier I (`c7_lower_polak_schrijver`) |
| Itty et al. (2026) | `ValidTuple.lean` | `3.258020737293` (`134,753^(1/10)`) | `10` | `+1.5477e-4` | Tier I (`c7_lower_itty`) |
| Gao / BPZ v1 (2026) | `HeteroLayered.lean` | `3.258805369885465` | `200` | `+7.8463e-4` | Tier I (`c7_lower_bpz_v1_15`) |
| **M3 (`FrontierLower`)** | Repo M3 | `3258822357711717 / 10^15` | `220` | `+1.6988e-5` | Tier I (`c7_lower_frontier`) |
| **M4 (`PortfolioLower`)** | Repo M4 | `3258827798879807 / 10^15` | `220` | `+5.4412e-6` | Tier I (`c7_lower_portfolio`, beats BPZ v1) |
| **M1 (`TandonLower`)** | Repo M1/M4 | `3258835618853760 / 10^15` | `620` | `+7.8200e-6` | Tier I (`c7_lower_m1`, beats BPZ v2 `3.258828` & Tandon `3.258833`) |
| **M7 (`ParityPeakLower`)** | Repo M7 (`J10^{++}`) | `3258838085571675 / 10^15` | `660` | `+2.4667e-6` | Tier I (`shannon_capacity_c7_lower_parity_peak`, beats bundle `M_660`) |
| **M9 (`W2BLower`)** | Repo M9 (`J10^W2B + J15^W2B`) | **`3258838151461088 / 10^15`** | **`660`** | **`+6.5889e-8`** | **Tier I (`shannon_capacity_c7_lower_w2b`, current certified frontier)** |
| **Complement `C_7^c`** | Repo (`ComplementLower.lean`) | **`2036581869953041 / 10^15`** | **`140`** | **`+0.00603868` vs BH** | **Tier I (`c7_compl_lower_frontier`, beats $17^{1/4}$)** |

---

## 3. Finite-Power Records (`alpha(C_7^⊠d)`)

| Dim $d$ | Pure-Kernel Lean 4 (Tier I) | Exact-Integer Frontier (Tier II) | Rate $\alpha^{1/d}$ | Gain / Mechanism | Source / Declaration |
|---:|---|---|---:|---|---|
| `1` | **`= 3`** (exact) | `3` | `3.0000000000` | Optimal single-letter | `alpha_c7_pow1` (`SmallPowers.lean`) |
| `2` | **`= 10`** (exact) | `10` | `3.1622776602` | Optimal $C_7^{\boxtimes 2}$ | `alpha_c7_pow2` (`SmallPowers.lean`) |
| `3` | **`= 33`** (exact) | `33` | `3.2075343300` | Pure-kernel SWAR + Farkas proof | `alpha_c7_pow3` (`AlphaC7Cube.lean`) |
| `4` | **`108 ≤ α ≤ 114`** | `108 ≤ α ≤ 112` | `3.223710..3.253166` | Tier I Orbit `#206` + Tier II $N=113$ solver | `c7_pow4_sandwich`, `n113_solver.cpp` |
| `5` | **`367 ≤ α ≤ 399`** | `367 ≤ α ≤ 392` | `3.257866..3.301081` | Slice $4 \to 5$ bridge + Polak–Schrijver `367` | `c7_pow5_sandwich` |
| `6` | **`≥ 1,109`** | `≥ 1,109` | `3.2172780133` | `+8` over $3 \times 367$ (`Trie7 6`) | `c7_pow6_lower` (`Pow6Lower.lean`) |
| `7` | — | **`≥ 3,686`** | `3.2286614602` | Exact $C_7^{\boxtimes 7}$ packing (`10 × 367 + 16`) | Tier II exact witness (`witness_k7_3686`) |
| `8` | **`≥ 12,119`** (`Pow8Lower`) | **`≥ 12,127`** (Sprint 4) | `3.2394342693` | `+16` over $33 \times 367$ via rich `Q1` + relaxed `QH⊄QV` split-port | `c7_pow8_lower`, `witness_d8_splitport_12127.json` |
| `9` | **`≥ 39,652`** (`Pow9Lower`) | **`≥ 39,660`** (Sprint 4) | `3.2428590969` | `+24` over $108 \times 367$ via `|R|=4`, `kept=107/108` split-port | `c7_pow9_lower`, `witness_d9_splitport_39660.json` |
| `10` | **`≥ 134,753`** (`Pow20Lower`) | `≥ 134,753` | `3.2580207373` | Compositional `Gamma_19` `SepFamily` (`clean=27,492` in Sprint 4 `G10A_het`) | `c7_pow10_lower` (`Pow20Lower.lean`) |
| `11` | — | **`≥ 407,155`** (Sprint 4) | `3.2357738516` | `+152` over $1,109 \times 367$ (`|R|=24`, `kept=1104/1109`) | Tier II streaming C++ (`witness_d11_splitport_407155.json`) |
| `12` | — | **`≥ 1,352,834`** (Sprint 4) | `3.2429260284` | `+72` over $3,686 \times 367$ (`|R|=12`, `kept=3683/3686`) | Tier II streaming C++ (`witness_d12_splitport_1352834.json`) |
| `13` | — | **`≥ 4,450,641`** (Sprint 4) | `3.2465128063` | `+2,968` over $12,111 \times 367$ (`d=8` `12,127`-core `|R|=4`) | Tier II streaming C++ (`witness_d13_splitport_4450641.json`) |
| `14` | — | **`≥ 14,555,236`** (Sprint 4) | `3.2482109963` | `+2,952` over $39,636 \times 367$ (`d=9` `39,660`-core `|R|=2`) | Tier II streaming C++ (`witness_d14_splitport_14555236.json`) |
| `20` | **`≥ 18,184,254,657`** | `≥ 18,184,254,657` | `3.2582527857` | `+3,698,754` over $\Gamma_{15}^4$ (`49`-block `Gamma_19`) | `c7_pow20_lower` (`Pow20Lower.lean`) |

---

## 4. Universal Obstruction Theorems & Closed Mechanisms

### 4.1 Pure-Kernel Certified Obstructions (Tier I)
1. **Galois Unattainability (`CubicBounds.lean`):** `c7_lovasz_unattainable` — $\vartheta(C_7)$ satisfies $t^3 + 7t^2 - 49t + 49 = 0$ with positive conjugate $\vartheta_{\mathrm{conj}} \in (0,3)$, so $\alpha(C_7^{\boxtimes d})^{1/d} < \vartheta(C_7)$ strictly for all $d \ge 1$.
2. **Non-Perron Barrier (`NonPerronBarrier.lean`):** `lovaszThetaC7_pow_not_perron`, `no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow` — another root satisfies $\beta < -11$, so no finite non-negative integer transfer matrix can hit $\vartheta(C_7)^d$ for any $d > 0$.
3. **Complement-Duality Bottleneck (`ComplementDuality.lean`):** `complement_duality_bottleneck`, `no_functional_le_lovasz_beats_c7` — any $\boxtimes$-submultiplicative functional $F \ge \alpha$ beating $\vartheta(C_7)$ must satisfy $F(\overline{C_7}) > \vartheta(\overline{C_7}) = 1 + \sec(\pi/7)$.
4. **Universal Higher-Order Clique-Tensor Collapse (`HigherOrderPartitionRank.lean`):** `cliqueTensor_partitionRank_ge_minrank_algClosure`, `cliqueTensor_sliceRank_ge_minrank_algClosure` — for **every** order $m \ge 2$ and **every** field $\mathbb{F}$, slice and partition rank collapse to $\ge \operatorname{minrk}_{\overline{\mathbb{F}}}(G)$ (`≥ 4`, `≥ 12`, `≥ 35` on $C_7, C_7^{\boxtimes 2}, C_7^{\boxtimes 3}$), closing the $K = \exp(\Omega(d))$ loophole past Bukh–Cox.
5. **Cellular Sheaf, Octonion & 2-State SFT Barriers (`SheafAndSFTBarriers.lean`):**
   - `sheaf_block_psd_lovasz_collapse`: rank-$r$ block-PSD cellular sheaf SDPs collapse to $\ge \vartheta(G)$.
   - `octonion_I3_in_O2_exact`: exact $3 \times 2$ integer Fano-octonion factorization of $2I_3$ proving non-associative outer-product rank fails $\alpha$.
   - `sft_two_state_perron_le_indepWeight`: $S=2$ delayed-separation SFT spectral radii collapse to $\le \alpha_w(\Gamma)$.
6. **Universal $\otimes$-Closed & All-Power Copositive Collapse (`ConicSubmultCollapse.lean`, Milestone M12):**
   - `tensor_closed_copositive_collapse` & `conic_family_collapse_c7_ge_lovasz`: any copositive cone family $\{\mathcal{K}_n \subseteq \mathcal{COP}_n\}$ containing $Z_{E_2}$ and closed under $Z_{E_2} \otimes \cdot$ collapses to $\mathcal{K}_n \subseteq \mathcal{PSD}_n$, forcing $F_{\mathcal{K}}(C_7) \ge \vartheta(C_7)$.
   - `tensor_power_copositive_iff` & `c7_fitting_all_tensor_powers_copositive_ge_lovasz`: dropping all cone axioms and $Z_{E_2}$, proves $(\forall k \ge 1, M^{\otimes k} \in \mathcal{COP}) \iff M \in \mathcal{PSD} \cup \mathcal{NN}$ for all symmetric matrices $M$, whence all-power copositivity of $M - J_7$ forces $\vartheta(C_7) \le t$.
   - `a3_psd_plus_nn_copositive` & `a3_kronecker_not_copositive`: explicit $A_3 \in \mathcal{PSD}_3 + \mathcal{NN}_3$ failing copositivity at $A_3 \otimes A_3$ ($-1/3 < 0$ on the simplex).
7. **Prior Core Obstructions (`StructuralBounds.lean`, `MinrankLower.lean`, `SlicePotentialBarrier.lean`, `AsymptoticSpectrumProbe.lean`):**
   - Gilbert-32 $\vartheta'$ submultiplicativity failure, Haemers-27/Schläfli-27 Gate G3, Bukh–Cox $\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2$, universal-field $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$ and $(C_7^{\boxtimes 3}) \ge 35$, `1/2` cyclic slice-potential barrier, projective-rank obstruction ($\ge 7/2$), and Schrijver collapse on $C_7^{\boxtimes d}$.

### 4.2 Cross-Disciplinary Analytic & Computational Closures (Sprints 1–4, Tier III)
- **Sprint 1–3 (`paper/main.pdf`, Section 5):** Geometric/analytic/CVZ quantum tensor ranks ($\ge \operatorname{minrk} \ge 3.5$), all CQ/coherent/PPT/separable no-signaling quantum channels ($\ge \vartheta$), operator systems/block-minrank, `pmrank` (+ Ingleton), $\mathbb{F}_2$-Borel $\mathrm{Hom}$-SW, Fernández–Procacci $R_{\mathrm{FP}} \sim 1/(e \cdot 3^d)$, $O > 0$ Method-of-Types, non-Euclidean/tropical/semiring/$\mathbb{Q}_p$/Banach/SpiralCore bounds.
- **Sprint 4 Waves 1–2:**
  - *Crack 1 closed at $\vartheta(C_7)$:* Axiomatic singular-value sum gauge collapse ($\ge \operatorname{minrk}_{\mathbb{C}}$), Ando numerical-radius/Holbrook/non-symmetric spectral-radius failures, Krein $\pi$-index $c < 1$ G2 failure, exact $\mathbb{Z}_7^{1..3}$ DFT LPs ($= \vartheta^k$), copositive Motzkin–Straus $C_5^2$ violation.
  - *Crack 2 closed:* Full $z_{000} = 0$ domination across $d \in \{5,6,8,10\}$ full-size witnesses (`G10A.X` dominates all $7^{10}$ vertices), quantitative port-mass tradeoff decay under vertex trimming, $m=2,3$ 2D Wang-tile cylinder collapse.
  - *Crack 3 asymptotic escape closed:* Shor/Lasserre Level-1 $\vartheta_+$ cutting planes collapse $\Gamma_{19,P0}$ headroom (`v3_P0`: `3.259164 -> 3.258649`; `nt_P0`: `3.258853 -> 3.258829 < W2-B`).
- **Sprint 5 Socratic Discovery Frontier (Rounds 1–3 Independently Audited `PASS`):**
  - *Restricted $\mathrm{Las}_2(C_7^{\boxtimes 3})$ & Lift Obstruction (`containers_transport`):* Symmetry-reduced $\mathrm{Las}_2(C_7^{\boxtimes 3})$ (`m_orb=43`) drops to `34.689655` (`rate = 3.261369`, `+0.002531` above `W2-B`, SCS `optimal`), while Lovász-product lifts $Z_d = (\vartheta X^*_{C_7})^{\otimes d}$ collapse (`s=0`, OR-product `Las_2(C_7 * C_7) = 9`) and `SA_k + cliques` collapses to $(7/2)^d$ once $2^d \ge k$.
  - *Exact $W_5$ Circulant-Box Anatomy (`sphere_amorphous`):* Inverted signed-cyclic coordinates $y = \mathrm{circ}([0,1,6,4,1]) \tilde{u} \pmod 7$ map `367/367` of `G5_367` into $\{1..6\}^5$ (`327/367` in $\{2..5\}^5$); closed-form box edges, Hall coset matching saturation (`F_{7^m}`), $3\times 3$ shears (`A=0` sharp minimum), and 1-RSB/Lagarias–Shor walls are charted.
  - *Coding Conservation & König Collapse (`coding_polarization`):* Discovered `|Q_1|=10` matching `best_i5_q1.txt` obeying conservation $|R| + \text{kept} = 375$ (`1.03B` automorphisms), exact `d=660` `C32`/`b00` trade-off closure (`<= 0.9717 * M_W2B`), bipartite König-repair collapse on $I_b \cup Q_1^*$ (distinct-parent), and $2.716\text{M}$-vertex `d=11` ILS (`407,155`).
  - *Spectrum, Jordan Blocks & Tensor Escape Audits (`spectrum_new_point`):* Proved universal all-power copositive classification (promoted to Tier I `ConicSubmultCollapse.lean`), 50-digit nilpotent Jordan fitting counterexamples (`C_5: r=2`, `C_7: r=3`), GT $\mathrm{Las}_{1.5}(C_7^{\boxtimes 3}) = 35.243831$, and `Schur_gamma2_star` / non-PSD nuclear / Vrana / $II_1$-factor minrank (`>= 3.5`) collapses.
