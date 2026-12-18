# Stage 25 Campaign Archive (`research/04_specialized_attacks/stage25_theta_c7/`) — Complete Organized Summary (Cycles 1–9)

**Campaign Dates:** December 9–10, 2026  
**Swarm Architecture:** 4-worker lean swarm pinned to Gemini 4 Neon (XHigh) (`dual-theorist`, `primal-architect`, `cross-field-synth`, `theory-integrator`) — 100% CPU-only (`CUDA_VISIBLE_DEVICES=""`, `<= 24T`, `$0` cloud GPU spend), 100% zero-shared-code audited across every single cycle (`Cycles 1–9`, `454` tracked files).  
**Certified Asymptotic Corridor (Unchanged):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \approx 3.317667207394096 < 3.317667207395.$$
*(No files in `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, or older `research/` archives were modified.)*

---

## 1. Quick Navigation (Start Here)

| Document | Purpose |
| :--- | :--- |
| **[`STAGE26_HANDOFF_PROMPT.md`](STAGE26_HANDOFF_PROMPT.md)** | **Self-contained copy-paste `/swarm` prompt for the next Antigravity window (Stage 26)** — full project context, anti-drift rules, all Stage 1–25 seals, and sharpest direct attacks on exact $\Theta(C_7)$. |
| **[`CORE_THEORY_MAP.md`](CORE_THEORY_MAP.md)** | Plain-English living synthesis of all Stage 25 Cycles 1–9 theorems, obstructions, and cross-track discoveries. |
| **[`PLAN.md`](PLAN.md)** | Complete Rev 1–24 execution checklist, verdict matrices, and GitHub commit history (`b446ee3`..`6c0df1a`). |
| **[`integration/CYCLE5_GRAND_SYNTHESIS.md`](integration/CYCLE5_GRAND_SYNTHESIS.md)** | Unified 34-campaign synthesis for actual nonlinear $\Theta(C_7)$ (`Thm C5-1`, exact `NL-1`/`NL-2` two-branch upper bridge, 5D jamming physics). |
| **[`synth/CYCLE9_AUDIT_SYNTHESIS.md`](synth/CYCLE9_AUDIT_SYNTHESIS.md)** | Latest Cycle 9 zero-shared-code audit & exact primal–dual $Z(M)$ hole-packing unification. |

### Directory Map (`454` Tracked Files, Spotless Hygiene)
- **`integration/` (`7` files):** `BLACKBOARD_SYNTHESIS.md` (33-campaign audit), `CYCLE4_BLACKBOARD.md`, `CYCLE5_GRAND_SYNTHESIS.md`, `CYCLE6_CROSS_POLLINATION.md`, `CYCLE7_BLACKBOARD.md`, `CYCLE8_BLACKBOARD.md`, `CYCLE9_BLACKBOARD.md`.
- **`dual/` (`110` files):** `CYCLE1_REPORT.md` .. `CYCLE9_REPORT.md`, reproducible Python/C++ solvers, exact dual certificates, and `verify_cycle*_dual.py`.
- **`primal/` (`257` files):** `CYCLE1_REPORT.md` .. `CYCLE9_REPORT.md`, bit-sliced AVX-512 C++ engines, exact crystal witnesses (`d=5..12`), and `verify_cycle*.py`.
- **`synth/` (`77` files):** `CYCLE1_AUDIT_SYNTHESIS.md` .. `CYCLE9_AUDIT_SYNTHESIS.md`, independent zero-shared-code verifiers (`audit_cycle*_*.py`), Gate-`G1` refutation suites (`J_4, S_8, S_16`), and pre-flight harnesses.
- **`lean_proto/` (`1` file):** Archived zero-`sorry` finite-power prototype `Stage25Records.lean` ($\alpha(C_7^{\boxtimes 6}) \ge 1{,}118$, chiral $d=7 \ge 3{,}674$) — intentionally kept out of `ShannonC7/` per policy to reserve Lean 4 certification for asymptotic $\Theta(C_7)$ breakthroughs.
- **`scratch/`:** Empty temporary working directory (`TMPDIR` target).

---

## 2. Certified Stage 25 Breakthroughs (Zero-Shared-Code Verified)

### A. Asymptotic Upper-Bound Architecture (Track 1 — `NL-1` & $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$)
1. **Zero-Box Analytic Discrete Prékopa–Leindler (`Thm C5-A2.0`, `Thm C6-A1.3`):** 7-certificate `k = 8, 10` pure analytic family (`mpmath.iv(50)`, **0 boxes**) beats Gen 18's `386,171`-box bound by **`5.3304×`** 2D $\Delta_2$ area (`95.63%` of exact 1D envelope); 10-line `S3_6fold_unw` proves the exact `43.5425%` pure-kernel supremum.
2. **Edge-Tolerant Architecture A-II & Edmonds Matroid Double-Basis (`Thms C6-A1, C6-A2.1/A2.2, C7-A1, C7-A1.2..A1.4, C8-A2.2`):**
   - Universal Monomial-Rank Distance (`>= 0.160911 n`), Schur-Product Coset Cap (`m_bad/n >= 0.449234`, `2.52×` `G57(b)`), and 5-step Edmonds Matroid Partitioning + Unit-Column Extension (`Thm C7-A1`, $F(M) \le F(\widetilde{M})$).
   - Unconditional non-asymptotic **Block-Triangular Rigidity** (`Thm C7-A1.2`, $\kappa \ge 0.035121$), **Symplectic Phase-Space Bound $B_J(M)$** (`Thm C7-A1.3`, `Thm C8-A2.1`: random-dense $\alpha < 0.10 \implies F(M) \le 0.9073^d$), exact $7\times 7$ transfer-matrix kill of `UpperTri1s_d` (`Thm C7-A1.4`, `+0.4846` margin), and **Zero-Conjecture 2-Block Tilted `Tool A-1`** (`Thm C8-A2.2`, `270/4,545 = 1.90×` 1-block).
3. **Unconditional Weight-$\le 2$ Sparse-Rational Contraction (`Thm C9-B1A` & `C9-B1B`):** For ALL $d \ge 1$ (zero $w_0$ or $\alpha \to 0$ assumptions), every weight-$\le 2$ sparse-rational $M = S_1 S_2^{-1} \in \mathrm{GL}_d(\mathbb{F}_7)$ satisfies $F(M) \le 0.996387^{\lceil r_{\mathrm{mono}}(M)/47 \rceil}$ (`2`-regular: $0.991260^{\lceil r_{\mathrm{mono}}/15 \rceil}$), 100% re-proved across `4.16M` cases + `iv(50)` Sylvester SVD. Companion `Thm C9-B1B` certifies $w_0 \ge 3$ small-$\alpha$ cluster expansion (`K=3` margin `+0.6137`).
4. **Exact Signed-Parity Barrier (`Thm C8-A2.0`) & Primal–Dual $Z(M)$ Hole-Packing Unification (`Thm C9-B2'`):**
   - Proved exact `88.24% / 11.76%` $\Delta_2$ random-subspace island (peak `(0.29,0.32,0.39)`, parity gap `-0.0652`), proving no size-only coset cap closes that `11.76%` island without signed cancellation or hole-packing.
   - Unified Track 1 & Track 2 on the exact non-edge hole set $Z(M) = \mathbb{F}_7^d \setminus (\{-1,0,1\}^d + M^T\{-1,0,1\}^d)$: $|Z(M)|/7^d \le \mathcal{E}_2^{\mathrm{unif}}(M)$ (`7/9 = 0.7778^d` via 2nd-moment Chebyshev) vs. 3rd-block `{0,1}^m` injectivity $|Z(M)| \ge 2^{n-2d}-1$ (`0.2175^d` density), 100% edge-tolerant for `NL-1` (`|E_U| <= 7^{0.075756 n}`).
5. **Exact Nonlinear Heisenberg–Lovász Obstruction (`Thm C5-1`):** 4-line zero-computer proof passing Gate `G1` that no nonempty independent set of $C_7^{\boxtimes n}$ can have $\widehat{\mathbf{1}_I} \ge 0$ and zero active spectrum—explaining from first principles the `40%–47%` chiral sine dominance and `99.98%` destructive bispectrum cancellation of dense $C_7^{\boxtimes d}$ crystals.

### B. Linear-Code Landmarks (`[13, 8]_7` & `H_cyc`)
- **`Thm C6-A3.1`, `C7-A2.1`, `C8-A1.1`, `C8-A1.2`, `C9-A1`:** Unconditionally squeezed any hypothetical `[13, 8]_7` edge-free dual code $V$ from $d_1 \ge 3$ all the way to **$d_1 \in \{6, 7, 8\},\; d_2 \in \{9, 10\},\; d_3 \in \{10, 11\},\; d_4 \in \{11, 12\},\; d_5 = 13$** (checking `10.205B` pairs + `1.062B` triples in C++ with zero solutions).
- **`H_cyc(18, 4)` & `H_cyc(15, 4)` (Cycle 2):** First cyclic weight-2/weight-3-free $d_{\mathrm{dual}}=6$ AF saturated linear code (`15`-digit primal witness) and exact $k^*=3$ non-Kronecker contraction on `H_cyc(15, 4)`.

### C. Finite-Power & Primal Discoveries (Archived — Not Promoted to Lean)
- All-time general $d = 6$ record **$\alpha(C_7^{\boxtimes 6}) \ge 1{,}118$** (`+9` over `1,109`, strictly chiral, archived in `lean_proto/Stage25Records.lean`), chiral $d = 7 \ge 3{,}674$ (`+244`, plus `3,682` forged), non-`baseR5` $d = 8 \ge 12{,}119$, 3rd disjoint 5D crystal continent `det = 381` (`366`), unconditional Order-8 closure `cls 147 (Q_8)` & `cls 151 (Z_8) <= 363` (`Thm C4-B2-Q8Z8`), exact $\alpha(C_5 \boxtimes C_7^2) = 23$ & $\max Q = 106$, zero-loss `G_15 = H_7 ∪ T_0` ($\vartheta_w = 368.0396$, rate `3.259710`), and Twisted-Holonomy Abelian Coset-Cycle Liftings (`10,633` in 8D, `1,176,490` in 12D).

---

## 3. Permanently Sealed Approaches Newly Closed in Stage 25 (DO NOT RETRY!)

### Newly Closed Upper-Bound Mechanisms
- **Mixed-base co-homomorphism towers (`Phi_T`)** & single-bound co-homomorphisms (`#27`, `#30`, `Thm W30.4`).
- **Wang–Duan $\beta$-capacity** (zero-computer dephasing barrier) & **Oblique-projector `C_5 ⊠ H27` (`U3`)** (locally rigid, nuclear norm `45`).
- **Fixed-$a$ `WrapSlab`** (`d=4: 119.15, d=5: 401.75`, dilutes as $0.9479^{d-a}$, snaps at $d=6$) & **Umklapp `(-1)^u` $S^3$ / Chiral Enstrophy (`U1`)**.
- **Standalone $U \supseteq W$ Hoffman / Chebyshev / $L_{2p}$ / Cosine Riesz Products** (`|W|`-Floor Tautology + Gate `G1`).
- **ALL Multi-Term Group-Orbit & Dominated-Sum Block-Kronecker Genus-$g$ Duals (`Thm C4-G2`)**.
- **Four `NL-2` Nonlinear Bridge Candidates Cleanly Killed at Gate `G1` ($C_5^{\boxtimes 2m}$) / `Thm S42`:**
  1. Raw `N_-(I)` & `L1/N` (beaten by `Bernoulli` and `Stage15-Ghost`);
  2. Global additive-energy `Conj C6-B1` (refuted by triangularly twisted $C_5^{\boxtimes 2m}$ crystals, `Thm C6-B1`);
  3. Single-constant $L^\infty$ Fourier-spike `Conj C6-B2` (refuted by symmetric fiber-switch **`Thm C7-S1`** crystals `J_4: 0.600 -> S_8: 0.360 -> S_16: 0.323136` over `152.59B` freqs);
  4. Cyclotomic / Galois-norm quantization on $\mathcal{A}_n$ (killed by `Thm S42` + 1-vertex deletion `I \setminus \{x_0\}` losing `0.000%` asymptotic capacity);
  5. Coordinate-slice conditional energy `NL2-Slice` (refuted by $J_4^{\boxtimes m} \subset C_5^{\boxtimes 4m}$: `max_fib <= 4 < 5` on all `|T|=2` slices).

### Newly Closed Primal Lower-Bound Mechanisms
- **ENTIRE `baseR5` / `H_6` / `H_7` / `G_15` / `G_44` / `5+5` / `5+5+5` Manifold (PERMANENTLY RETIRED):**
  - 5D `|S| = 2M + h <= 742` conservation law + first-order phase barrier `M in (302, 355)` + Stage-20 `126`-pool single rattle cloud.
  - Exhaustive `0` free `+1`s & `0` `(2,1)` swaps across 10D `S2a(baseR5)`/`R10A` (`282.5M`v) AND all 8 `15D` `S3b` variants (`4.75T`v×8), `C21`, `J15^{W2B}`, `baseR5 × det382`.
  - Exact `baseR5` `H_6` Odd-Cycle LP Ceiling (`134,825 < 135,093`) closing ANY non-constant twisted fibers over `baseR5`'s `710`-v support.
  - `G_44^2` (`134,753`, `UB = 134,829 < 135,093`), `G_15^3` (`49,496,015`, `+0` over exact `H_7^3`), triangle-free backbone drag (`134,859 -> 133,959 -> 125,540`), and dense $d=5$ multi-crystal `P1/P2` 10D realizability chasm (`<= 99,090` / `+0` warm).
- **Exact Irreducible `[10, 5]_7` Quotient-$\vartheta(Q(H))$ Collapse Law** (`18` codes: $\vartheta(Q) \in [2.11, 7.00] < 8.0379$, smashing naive `9.6125`), **Kerdock `[10, 6]_7` D-Orbit Total Unimodularity** (`120/120` `+0`), non-symmorphic `p_m` quotient edge inflation, and `G_343 ⊠ G_343` (`3`-rigid at `49`).
- **Convex-Window Meyer / Continuous Kronecker Cut-and-Project Quasicrystals** (Brunn–Minkowski $\mathrm{vol}(W-W) \ge 2^m \mathrm{vol}(W) \implies (2^{-m})^{1/d}$ penalty).
- **7D Skew-Circulant Bragg (`r_min <= 1.815`), `C_5 ⊠ C_7^6` (`2,577`), & `C_5 ⊠ C_7^7` (`I_23 × baseR5` `8,441`, `+0`-rigid over `730.1M` moves).**

---

## 4. Honest Post-Mortem: Where Stage 25 Drifted & What Stage 26 Fixes

1. **Where we drifted:** Cycles 5–9 spent ~45% of Track 1 fire polishing `[13, 8]_7` finite non-existence (which moves asymptotic $\Theta(C_7)$ by `0.000000`) and Cycles 3–9 orbited `baseR5`'s 5D gravity well long after its structural ceiling was clear, while leaving **non-conic asymptotic-spectrum functionals $\Phi \in \Delta(\mathcal{G})$** (untouched Cycles 4–9) and **direct asymptotic $d \to \infty$ non-periodic primal constructions** largely unexplored.
2. **What worked brilliantly (keep in Stage 26):** Lean 4-worker swarm pinned to Gemini 4 Neon (XHigh), mandatory 5-minute `theory-integrator` Archive Deduplication Guard before heavy compute, ruthless `cross-field-synth` Gate-`G1` instant kills + 100% zero-shared-code audits, continuous GitHub checkpointing, zero premature Lean, and spotless CPU-only hygiene.
3. **Stage 26 Mandate:** See **[`STAGE26_HANDOFF_PROMPT.md`](STAGE26_HANDOFF_PROMPT.md)** — enforce the strict **Asymptotic $\Theta(C_7)$ Litmus Test** on every experiment, ban `[13, 8]_7` finite grinding and `baseR5` variants, and attack the exact corridor $3.258840066218353 \le \Theta(C_7) \le 3.317667207395$ directly across its three genuinely open frontiers.
