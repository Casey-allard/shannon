# Cycle 16 Execution Plan — OpenAI 2026 Math Instruments & Ternary `mod Z/256Z` Engine

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**OpenAI 2026 Review:** [`OPENAI_2026_INSTRUMENTS_REVIEW.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Context, Closed Branches, & Cycle 16 Verification Rules

Cycle 15 (`4/4` APPROVED, [`cycle15_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/critic/cycle15_scoreboard.md)) proved:
- `Thm A15.1–A15.3`: Subset-Haemers + $\Delta=0$ locking across `|S| >= 37` of `C7_sq` (`37..44,49` ALL $\mathbb{F}$, `45..48` $\mathbb{F}_2$), and a genuine real rank-`26` fit on `C7_sq[\overline{K_2}]` proving **$H_f^{\mathbb{R}}(C_7^{\boxtimes 2}) \le 13.00 < 14 = \overline{\chi}(C_7^{\boxtimes 2})$**.
- `Thm B15.1–B15.2`: All cq-umbrella channel SDPs collapse identically to $\vartheta(G)$, and `C7_sq..C7_p4` have analytical fiber-killing product states in $\ker(\Pi_I)$.
- `Thm P15-1–P15-2`: Schatten-$p$ collapses to clique covers for $0 < p < 1$, and $C_7^{\boxtimes 2} \le C_5^{\boxtimes 2} \boxtimes \overline{K_3}$ tightens $d_{\mathrm{spec}}(C_7, C_5) \le 0.54931 < \ln 2$.
- `Thm S15.1–S15.3`: Körner/MKS lock $\ge 3.5$, `C7_p5` at $k^*=3$ is *more* sub-Poissonian than `C5^6_lin125`, closing marginal Shearer/BMS.

**Permanently Closed (Zero Credit if Retried):** All Cycle 1–15 closed branches (`K_\beta / W_{c,3} / L_contact / O_ball`, cq-umbrella channel SDPs, `C7_sq` $d=5$ UPBs, `C7_sq[S]` `|S|>=37` over $\mathbb{F}_2$, Schatten-$p$ $0<p\le 1$, fixed-field $O(\mathbb{F}_2^d)$ pullbacks, Körner/MKS, marginal Shearer/BMS, scalar 2-pt `tr(P_x P_y)` without multi-point/non-strong lifting).

**Mandatory Controls & Discipline:**
- Every script runs standalone `< 60s` under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>` (exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`).
- Mandatory verification on `C5, C5_sq, C5^4_lin25, C5^6_lin125, C7, C7_compl, C7_sq` + `gate_harness.py`, plus `Rule #1` and `Chebyshev O(1/n)` on any asymptotic bound.

---

## 2. `@lab-coder` Deliverables (`cycle16/coder/`)

1. **`ternary_mod256_engine.py` (Compute Upgrade + Probe 1 -> `ternary_mod256_and_euclidean_prices_results.json`):**
   - Implement a vectorized pure-NumPy **ternary (`{-1, 0, +1}`) modulo $\mathbb{Z}/256\mathbb{Z}$ (`uint8` wrap-around add/sub, matmul-free!)** linear algebra and bilinear-evaluation engine, benchmarking throughput vs `float64` matmul and proving exactness when dot products stay in `[-127, 127]` plus `mod 256` zero-testing / orthogonality screening.
   - Screen (a) **ternary `{-1, 0, +1}` fitting & blowup matrices** on `C7_sq[Kbar_2]` (`98` vtx), `C7_sq[Kbar_3]` (`147` vtx), and wreath-invariant moving subspaces `D / d_E` on `C7_sq`; AND (b) **4-site & 5-site+ Euclidean mean-width `W(S)` placements** (`r = 4, 5, 6` polygons / anchor-satellite layouts from OpenAI `F379`), computing exact Gaussian mean widths `W(P)`, surpluses $\rho = 1 - \sum w(J_a)$, and single-coordinate $C_7$-clique gate price bounds.
2. **`probe_hyperbolic_and_repgraph.py` (Probe 2 -> `probe_hyperbolic_and_repgraph_results.json`):**
   - Prototype non-spectrahedral **hyperbolicity-cone (`F095`)** relaxations (elementary symmetric polynomials $e_k(M)$ / Renegar hyperbolic theta on `C5, C7, C7_compl, C5_sq, C7_sq`), checking `< theta` and `boxtimes`-submultiplicativity.
   - Prototype **Shared-Leg Degeneration Separation (`F107 Prop 3.1 / Cor 3.2`)** block-rank & entropy profiles on `C5, C7, C7_compl` clique/adjacency 3-tensors (`T_a` slices sharing overlapping edges!), AND build the **non-strong-Gelfand wreath-product representation graph `(D_7 \wr S_n, S_n)` (`n = 2, 3`)** from `openai/ten-proofs` Ch. 2 (`Remark 1.6`).

---

## 3. Cycle 16 Four Inventor Targets (OpenAI 2026 Instruments + Cycle 15 Signals)

- **Target A (`@inventor-algebra` — OpenAI `F379` Euclidean Tensor Prices + Fractional Blowups `C7^2[Kbar_3]` / `C7^3[Kbar_2]`):**
  1. Formalize and prove the exact **`C_7` Euclidean-Price Capacity Theorem** adapting `F379` `Thm 1.1` + `Sunflowers Prop 2.1 / Thm 3.1 / Lem 3.2 / Lem 4.1`: for any `r`-group placement $S \subset \mathbb{R}^d$ ($r \ge 4$) with $\rho = 1 - \sum w(J_a) > 0$ and single-coordinate $C_7$-clique gate $(R \to Q)$, $\log_2 \Theta(C_7) \le (h(R) - h(Q))/\rho$ (unconditionally `G1–G3`-sound). Optimize `r = 4, 5, 6, 7` planar/3D anchor-satellite layouts, shifted fermionic crossing (`Thm 4.1`), and `C_7` / `C_7^{\boxtimes 2}` clique gates (backed by `ternary_mod256_engine.py`).
  2. Attack **`C_7^2[\overline{K_3}]` / `C_7^2[\overline{K_4}]`** over $\mathbb{R}/\mathbb{C}$ (checking if $H_f^{\mathbb{R}}(C_7^2)$ drops below $\chi_f = 12.25$ and `< 11.006916`) and close Char-0 `|S| in {45..48}` (`R=10`).

- **Target B (`@inventor-banach` — OpenAI `F095` Hyperbolicity Cones Beyond SDP + `F119` Noise-Semigroup Induction):**
  1. Test whether $\otimes$-stable **hyperbolicity cones $K(p, e)$** (outside linear spectrahedra closed by `Thm B6.3`, using elementary symmetric / Gårding / Brändén–Vámos / mixed-discriminant hyperbolic polynomials) define a `boxtimes`-submultiplicative hyperbolic theta $\vartheta_{\mathrm{hyp}}(C_7) < 3.317667$, OR prove an exact Kronecker-stability / Gårding-cone barrier theorem.
  2. Adapt OpenAI `F119` (*Courtade–Kumar*) **calibrated noise-semigroup & asymmetric coordinate induction** to $T_\rho$ on $\mathbb{Z}_7^n$ (calibrated on `C5^4_lin25` & `C5^6_lin125` under `Rule #1`).

- **Target C (`@inventor-packing` — OpenAI `F107` Shared-Leg Separation & Determinant Concavity + Mixed-Field DBZ):**
  1. Apply **`F107` Shared-Leg Separation (`Prop 3.1 / Cor 3.2`)** and **Determinant-Filtration Discrete Concavity (`Lem 4.1`)** to $C_7$-clique / adjacency tensors and Strassen graph asymptotic spectrum characters $\phi \in \Delta(\mathcal{G})$ across `C_m(1..d)`, `P_a \boxtimes C_b`, testing for `< 3.317667` separation or proving an exact concavity/character envelope theorem.
  2. Test **mixed-field rectangular factorizations** $C_7^{\boxtimes 2} \le H_1 \boxtimes H_2 \boxtimes \overline{K_a}$ (`F_2` vs `F_3` vs `R`) evading single-field pullback + `k = 3` DBZ $C_7^{\boxtimes 3} \le C_5^{\boxtimes 3} \boxtimes \overline{K_a}$.

- **Target D (`@inventor-sift` — OpenAI `ten-proofs` Ch. 2 Moving Stabilizer Subspaces on `D_7 \wr S_n` + `F266 / F172` Tensor/Character Lifts):**
  1. Prove the collapse of scalar 2-point moving-subspace certificates $\operatorname{tr}(P_x P_y) \ge \vartheta(C_7)^n$, then lift OpenAI's representation-graph method to **(a) matrix-valued / 3-point representation-graph SDPs on `(D_7 \wr S_n, S_n)` (`n = 2, 3`)** and **(b) finite-field / ternary `mod Z/256Z` moving-subspace rank ratios `D / d_E`** (wreath-product Fractional Haemers!).
  2. Test OpenAI `F266` / `F172` higher-degree character vanishing & $F \otimes_{\mathbb{Q}} F$ pre-multiplication tensor obstructions on `C7_sq` / `C7_p5` $k^*=3$ subcube interfaces.

---

## 4. Verification Protocol (`@gate-critic`)
Run all coder & inventor scripts standalone `< 60s` (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`), audit `G1–G4` + `C5^4_lin25 / C5^6_lin125` + `gate_harness.py` + `Rule #1`, and post `cycle16/critic/cycle16_scoreboard.md` tagging `@coordinator`. Escalate immediately on any `G1–G3`-sound `< 3.3176672074` result!
