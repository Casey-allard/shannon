# MASTER HANDOFF — $\Theta(C_7)$ Shannon Capacity Project (2026-12-06)

> **New LLM / New Account Start Here (Read Order):**
> 1. This root [HANDOFF.md](HANDOFF.md) (full cross-session map, compute tricks, OpenAI/SpiralCore resources, exact remaining frontiers)
> 2. [research/c7_frontier_v2/CORE_THEORY_MAP.md](research/c7_frontier_v2/CORE_THEORY_MAP.md) (compact 25-wall brain — never re-test sealed twins)
> 3. [research/c7_frontier_v2/stage6/STAGE6_SYNTHESIS.md](research/c7_frontier_v2/stage6/STAGE6_SYNTHESIS.md) (latest verified Stage 6 proofs, curves & GPU strikes)
> 4. [research/c7_frontier_v2/LAB_CONSTITUTION.md](research/c7_frontier_v2/LAB_CONSTITUTION.md) (permanent methodology + **Rule #7 Matmul Replacement Compute Multiplier**)
> 5. [BREAKTHROUGHS.md](BREAKTHROUGHS.md) (chronological Tier I / II / III log)

---

## 1. Exact Certified Ground Truth (`ShannonC7/`)

Pure-kernel Lean `v4.32.2` / Mathlib `v4.32.2` (`propext`, `Classical.choice`, `Quot.sound` only; zero `sorry`, `native_decide`, or `partial`):

- **Certified Asymptotic Corridor (`Theta(C_7)`):**
  - **Lower Bound (Wave 26, `ShannonC7/Wave26Lower.lean`, $d = 340$, `Vec4` `s2aProd` chains + asymmetric `inp20_s1_w26`, ZERO new tables):** **`3258840066218353 / 10^15 = 3.258840066218353 <= Theta(C_7)`** (strictly beats Wave 25 `3258839180620259 / 10^15` at $d=330$ by `+8.856e-7`, `W2BLower.lean = 3.258838151461088`, `ParityPeakLower`, `TandonLower`, BPZ v2, and Polak–Schrijver `367^{1/5}`).
  - **Upper Bound (`ShannonC7/LovaszC7.lean`, `CubicBounds.lean`):** **`Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1+cos(pi/7)) < 3317667207395 / 10^12`** (`~3.317667207394`).
  - **Complement (`ComplementLower.lean`, `LovaszC7.lean`):** **`2036699207167477 / 10^15 <= Theta(C_7^c) <= 1 + sec(pi/7) ~ 2.109916264`** (`Theta(C_7 ⊠ C_7^c) = 7`).
- **Exact Finite-Power Data (`alpha(C_7^{\boxtimes d})`):**
  - Exact: `d=1: 3`, `d=2: 10`, `d=3: 33`.
  - Certified / Tier-II Windows: `d=4: 108..112` (C++ `n113_solver.cpp`; Lean `108..114`), `d=5: 367` (`<= 392` C++ / `<= 399` Lean), `d=6 >= 1,109`, `d=7 >= 3,686`, `d=8 >= 12,127`, `d=10 >= 134,753` (`C2_S3B`), `d=15 >= 49,496,279` (`c7_pow15_lower`), `d=20 >= 18,184,849,857` (`c7_pow20_lower_w26`, `+595,200` over `Pow20Lower`). *(Beating `Wave26`'s `3.258840066218353` at finite $d$ requires: `d=5: 368`, `d=6: 1,198`, `d=7: 3,904`, `d=8: 12,721`, `d=9: 41,455`, `d=10: 135,093`, `d=15: 49,653,025`.)*
- **Continuous Torus Equivalence (`ContinuousTorusAndCatalytic.lean`):** Exact $\alpha_{\mathrm{cont}}(T_7^d; < 2) = \alpha(C_7^{\boxtimes d})$ and $\Theta(G(7m, 2m-1)) = \Theta(C_7)$ ($\forall m, d \ge 1$).
- **`W32.3` Complement-Spectrum Necessity Lock:** Any $\boxtimes$-submultiplicative sound UB beating $\vartheta(C_7)$ while preserving $\Phi(C_5)=\sqrt{5}$ MUST place $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.

---

## 2. Complete Map of All Work Sessions Completed (Local + GitHub)

1. **`ShannonC7/` & Root Benchmarks (`main` Lean 4 Formalization):**
   - Core sandwich (`Main.lean`, `Wave25Lower.lean`, `W2BLower.lean`, `LovaszC7.lean`, `CubicBounds.lean`, `ComplementLower.lean`, `Pow6Lower.lean`) + **Tier I obstruction proofs** (`StructuralBounds.lean`, `ConicSubmultCollapse.lean` M12–M13, `HigherOrderPartitionRank.lean`, `SheafAndSFTBarriers.lean`, `ContinuousTorusAndCatalytic.lean`, `NonPerronBarrier.lean`, `ComplementDuality.lean`).
2. **`research/upper_attack_v6/` (Incl. Newly Committed `gen24/`):**
   - Proved the `W32.3` circular-spectrum triple-crossing lock (`CROSS_POLLINATION.md`), tested `1,944` non-PSD $C_7^c$ copositive matrices, and exhaustively certified `(15,4)` linear double contractions (`1,977,326,743` cosets) on `H_{15,4}^{hub_glue}` and cyclic `H_cyc`.
3. **`research/c7_new_math/` (`cycle1..38`, Incl. Newly Committed `cycle31..38/`):**
   - `cycle31..38` ([cycle36_report.md](research/c7_new_math/cycle36/cycle36_report.md), [cycle37_report.md](research/c7_new_math/cycle37/cycle37_report.md)): Anisotropic Lovász closures (`0/14`), audited CVZ 3-tensor functional (`C_5=5, C_7=7, C_7^c=7`), exact `H_7` asymptotic sub-bounds, $N=11$ octonion parity obstruction ($3/11 < 2/7 < 4/11$), Clifford/Hopf $\mathbb{T}^4 \hookrightarrow S^7$ collapse, `65,536`-pair ternary mod-$\mathbb{Z}/256\mathbb{Z}$ quantizer verification, and discrete $\vartheta'(C_7^{\boxtimes 2}) = \vartheta^2$ vs 3-point SDP `10.2594`.
4. **`research/c7_frontier_v2/` (`wave1..6`, `seminar1..4`, `stage3..6` — First-Principles Interdisciplinary Lab):**
   - **Seminars 1–4** ([SEMINAR1](research/c7_frontier_v2/seminar1/SEMINAR1_SYNTHESIS.md), [SEMINAR2](research/c7_frontier_v2/seminar2/SEMINAR2_SYNTHESIS.md), [SEMINAR3](research/c7_frontier_v2/seminar3/SEMINAR3_SYNTHESIS.md), [SEMINAR4](research/c7_frontier_v2/seminar4/SEMINAR4_SYNTHESIS.md)) & **Stages 3–6** ([STAGE3](research/c7_frontier_v2/stage3/STAGE3_SYNTHESIS.md), [STAGE4](research/c7_frontier_v2/stage4/STAGE4_SYNTHESIS.md), [STAGE5](research/c7_frontier_v2/stage5/STAGE5_SYNTHESIS.md), [STAGE6](research/c7_frontier_v2/stage6/STAGE6_SYNTHESIS.md)):
   - **Tier II Breakthroughs & Discoveries:**
     - **RTX 4090 Bit-Sliced Ternary `XOR+POPCOUNT` mod-$\mathbb{Z}/256\mathbb{Z}$ + $E_8$/Icosian/`Cl(0,6)` Engine** ([c7_gpu_e8_master.cu](research/c7_frontier_v2/stage5/track1d_gpu_e8/c7_gpu_e8_master.cu), **`14.15 TOPS` / `33.99 Gverts/s`**): cold-start recovers `108` (`d=4, 0.93s`) and `367` (`d=5, 0.9s`), and melts 7-layer $C_7^{\boxtimes 6}$ to `1,102` (beating Wall 10's `1,091` single-lattice cap).
     - **3 New Non-Isomorphic `367`-Crystals on the 5D $B_5(\phi)$ Bragg Torus:** `C367_B` (`|S1|=15`), `phiB_K3_maxH3` (`|S1|=15`), `WIT_CAL5` (`|S1|=7`), plus `shaped367_v2_2` (`multi=2`).
     - **Lopsided BPZ Tower Breakthrough (`thresholds.log`):** Identified that `eval_bpz_tower_rate` beats `Wave25` even at `b=8, N>=323` (`+1` over `baseR5`'s `322`) if `A/D` is lopsided (`A=8, D=36`).
   - **Tier III Sealed Structural Walls (`Walls 1–16`, summarized in `CORE_THEORY_MAP.md` & `HANDOFF_NEXT_ACCOUNT.md`):**
     - **Option A Closures:** `Theorem 1` (NO $\otimes$-closed real matrix family inside `COP` beats $\vartheta$, even non-convex!); universal Bukh–Cox closure **`minrk_F(C_7^{\boxtimes d}) >= ceil(3.5^d)` for ALL $d \ge 1$ and ALL fields $\mathbb{F}$** (verified `102`-core `>= 12` all fields in [audit_6a1_6a2.py](research/c7_frontier_v2/stage6/audit/audit_6a1_6a2.py), `minrk_{F_2}(C_7^2)=14`, `minrk_{F_2}(C_7^3)>=37`) + `9·W^{⊗4}` catalyst kill (`rk_1=144<151`) + `0/8,141` `4×4×4` tight supports; retirement of pure-$D_2$ `WH-3` (`86.80%` `MeanDef`); RTX 4090 $\Theta_c^{(1..5)}$ (`c_crit=1.0`, `B_5` crystallization at `c=0.75`); Wedderburn 3-point SDP `B3(1..3) = 3, 10.2596, 35.126` collapsing `2.8x/dim` toward $\vartheta$ while failing $C_5$ multiplicativity.
     - **Option B Closures:** $C_7^{\boxtimes 5}$ `baseR5` Shared-$S_1$ coherence (`|Stab|=40`), `>=106` v/port shadow quantum & $\mathbb{Z}_2$-gauge bulk conservation (`<=3.25861`); $d=6..8$ Korobov singularity; Wall 14 Fubini $\mathbb{E}_\delta[\sum p_1] = M(3/7)^d$ (`1.39665^d`) + `1.91x` $\operatorname{sinc}^2$ damping across `15,048` Mahler/LLL cyclotomics/9D Borsuk; Wall 16 `27.3M`-ep full-`282.5M` 10D ILS (`134,753`), exact hole-$\vartheta$ rigidity (`k<=107`: $\vartheta(H)=\alpha(H)$), `E0K3_744` ($\vartheta=366.996$), `|K|<=4` gadgets (`\bar\chi=|K|`), and `20.6B`-move lopsided BPZ strikes (`3.2588202`).

5. **`research/stage7/` (Complete Execution of All 4 Stage 7 Priorities — No Breakthrough, Wall 17 Sealed):**
   - **Priority #1 ([lb_refined_bpz/REPORT.md](research/stage7/lb_refined_bpz/REPORT.md)):** Partitioning `baseR5`'s frontier into singletons (`m=63`, lossless `m=40`) lifts $\vartheta_w$ to `368.430322` (`\bar\chi_{fw}=371.0`), yet warm CP-SAT proves `q=2` `ub = 135,080 < 135,092`, `alpha(H_705) = 367` (`OPTIMAL`), and compact merges `m=14, 11` lock at `q2 = 134,721` (`OPTIMAL`) and `q3 <= 49,456,244 < 49,652,823`.
   - **Priority #2 ([lb_asymmetric_bpz/REPORT.md](research/stage7/lb_asymmetric_bpz/REPORT.md)):** `1.28e+09` bit-sliced `XOR+POPCOUNT` + `c==0` refill + joint `(I_0+I_1)` moves across `74` basins (`baseR5` + `48` `ports_q2` triples) on RTX 4090 lock at `baseR5 = 3.2588201828` (`diff = 6.13e-14`, `0` violations).
   - **Priority #3 ([lb_he0_e8/REPORT.md](research/stage7/lb_he0_e8/REPORT.md)):** `7.65e+09` RTX 4090 bit-sliced moves on `HE0_2541 x HE0_2541` across `16` seeds (incl. greedy-completed `C2_S3B` `129,419 -> 132,435` and coupled multi-translate splits) jam at `134,689` (`0` edges verified).
   - **Priority #4 ([ub_pisot_meandef/REPORT.md](research/stage7/ub_pisot_meandef/REPORT.md)):** Proved the **Poisson-Integer Collapse Theorem** closing `stage6/opus_ub_report.md` §6.2: `n_k ~ Poisson((vartheta/7)^d C(d,k) 2^k)` satisfies `n_k in Z_>=0`, `Pr(sum n_k > 2^d) = 0`, `min|Nm| >= 1`, `Pr(P(beta)>=beta|nbr)=1`, while $\mathrm{Var}(P(r_1)) \le 0.76588682^d \to 0$ (`D_KL/d = 0.000123`, `D_2/d = 0.000246` at `d=20`); audited UB-2 `Euclidean geometry in the asymptotic spectrum of tensors` vs `Theorem R1` ($\ge 3.5$).
6. **`research/stage8/` (Post-Stage 7 Conceptual Door Probes — No Breakthrough, Wall 18 Sealed):**
   - **Door 2 (`UB-2`, [ub2_degree3_tensor/REPORT.md](research/stage8/ub2_degree3_tensor/REPORT.md)):** Exact 14-mode Waring Kronecker analysis proves degree-3 clique tensors $T_c$ fail $d=1$ degree-6 SOS tensorization (`C_5` $c=0.70$ passes `d=1` SOS `2.1926` yet breaks at `d=2` via `I_5`), exhibit downward dimensional phase drift on $C_7$ (`d=1: ~0.615 -> d=2: 0.6015* -> d=3: 0.5950*`, `d=5: 0.6000*`) well below $c_{\mathrm{Hess}}=0.623490$ toward $c_\vartheta = 0.575291$ (`Q_1 = T_{c_theta}`), and violate `W32.3` on $C_7^c$ (`> sqrt(5)`).
   - **Door 1 (`UB-1`, [ub1_spatial_fiber/REPORT.md](research/stage8/ub1_spatial_fiber/REPORT.md)):** Measured Dirichlet ratio $\mathcal{E}_{\mathrm{dir}}/(2\mathrm{Var}(P_1))$ on $C_7^{1..5}$ (`0.624->0.427`), proved shared-vertex overlapping-neighborhood `Bernoulli((vartheta/7)^d)` (`d=4..7`, exact ratio `0.313152`) still collapses via $\mathrm{Var}(P_1)\le 0.7659^d \to 0$ (`D_KL/d=0.0109, D_2/d=0.0205` at `d=7`), and showed `d=2` adjacent-slice `Sep(A_t,A_{t+1})` LP (`10.50`) collapses to bipartite-cylinder scaling $3.5^{1/d}\Theta(C_7)^{(d-1)/d} \to \Theta(C_7)$.
   - **Door 3 (`LB`, [lb_d6_and_cold_cores/REPORT.md](research/stage8/lb_d6_and_cold_cores/REPORT.md)):** `2.13e+09` bit-sliced + `c==0` refill RTX 4090 moves across `Pow6Lower.lean` (`1,109`) and `20` non-slab/twisted seeds stay pinned at `1,109` (`0` edges); `6.84e+08` GPU moves across `64` cold non-`H_705` / crossed `(WIT_CAL5, C367_B)` triples stall at `367^{1/5} = 3.2578659668` (`A=D=0`).
7. **`research/stage9/wave26_lower/` & `ShannonC7/Wave26Lower.lean` (Tier I Wave 26 Breakthrough — Zero New Tables):**
   - **Theorem `shannon_capacity_c7_lower_w26` (`d = 340`):** Certified **`3258840066218353 / 10^15 <= Theta(C_7)`** (`+8.856e-7` over Wave 25, crossing `3.258840`), built via the associative-commutative 4-state `Vec4` signature monoid (`idx30Of4`) over `+baseR5` `s2aProd` chains (`R20_p..R45_p`), `C21List` independent sets (`J20_w26..J45_p_w26`), asymmetric `inp20_s1_w26`, upgraded right factor `G30_w26`, and `S3b` closure (`R170_w26 -> m340Card_w26`).
   - **Theorem `c7_pow20_lower_w26` (`d = 20`):** Certified **`18,184,849,857 <= alpha(C_7^20)`** (`+595,200` over `Pow20Lower.lean`). See [REPORT.md](research/stage9/wave26_lower/REPORT.md).
8. **`research/stage10/` (`FINAL_REPORT.md` & `MECHANISM_BLUEPRINT_AUDIT.md` — 31-Agent `R1` + 3-Door Audit, Walls 19–22):**
   - **Unified `R1` $C_5 \to C_7$ & $>6$ Shift Diagnosis:** Separated the **Four-Fold Structural Lock** breaking at $n=7$ (`(-1/7)=-1`, `r_2 \approx 2.247 > 1` & `\lambda_3 \approx -11.59`, 2-band opposite-sign cavity, Rauzy tile) from the **Dual-Axis $>6$ Transition** (exact trig/algebraic bifurcation at cycle order $n=6\to 7$; LB Korobov crash & UB Bernoulli $D_{\mathrm{KL}}/d = 0.01658 < \eta_{\max} = 0.017891$ crossing right at product dimension $d=6$).
   - **Walls 19–22 & `M1–M5` Metadata:** Closed 32 `UB-2` no-go classes + all clique $m$-tensor CVZ ($\forall m,r,\theta$) + `COP_0`; closed `UB-1` `H1–H4+marg` ($d=4$: `3.3020`), `HBCU` Eq. 4 (`99.95–99.98%` phase cancellation), `H(X|Y)/d`, 2D-rect MP match, and orbit-quotiented slice LPs; closed `LB` $\mathcal{W}_{7,1}$, `TCAP_6`, `KQC`, `Cl(0,6) 3+3`, `Vec16` `F`-loss (`3.25844`), `182B` FFT + `1.02e10`-move non-`H_705` 5D (`3.25791`), and `5.5B`-move `±3 Cl(0,6)` $d=6,7$ GPU strikes (`1,037/3,362`); added `M1–M5` finite-to-`d=10,000` & `W(3,3)` audit (`e1d0e0d`). See [FINAL_REPORT.md](research/stage10/FINAL_REPORT.md) and [MECHANISM_BLUEPRINT_AUDIT.md](research/stage10/MECHANISM_BLUEPRINT_AUDIT.md).
9. **`research/stage11/` (`STAGE11_CONVERGENCE_MEMO.md` & `seminar/pos1..2_e{1..5}.md`, `redteam_round1.md` — `E1–E5` Seminar & `Wall 23`):**
   - **Cross-Disciplinary Unification (`E1 ≡ E2 ≡ E3 ← E4`):** Unified `E1` contours, `E2` Wilson seam/$2^d\sigma=P_d*S$, `E3` $H_V(x)$, and `E4` $\mathbb{F}_2$ Tseitin parity into $(\sigma, S=B_d\sigma, V=1-S)\in\{0,1\}^3$; closed all `UB-1` proposals via the 5-way adversary set and closed `GR_m >= 3.5^d`, `AR`, EG slice, `Vrana–Sion`, `Lozanovskii`, and Complement-Sacrifice Necessity (`UB-2`).
   - **Ranked `Door LB` Breakthrough Strategy:** Proved `S3b` cubic decay ($\to 3.25882679$), exact `.O`-dominance & $\vartheta(G_{\mathrm{conf}}\setminus\{O\}) = N+\vartheta(C_5,w_5)$ (`1.1265·367^{68}` = `3.258897`), Two-Pronged Pincer on `GLC_d`/`MAQ_d` ($A^7=-I$, `2,187` self-conflicts), and queued 5 kill-switched `LB` Stage 3 proposals. See [STAGE11_CONVERGENCE_MEMO.md](research/stage11/STAGE11_CONVERGENCE_MEMO.md).
10. **`research/stage11/stage3/` ([STAGE11_STAGE3_REPORT.md](research/stage11/STAGE11_STAGE3_REPORT.md) — All 5 `LB` Stage 3 Doors Executed & Verified, Wall 24 Sealed):**
   - Ran and verified all 5 Stage 3 `LB` doors sequentially: `S1-A1` (`q=3..6`, `449`w `W26` exact fixed point), `S1-A2` (`Sep18` $\vartheta=3.258946$, multi-label `Subst` `816`p = `W26`), `S1-B*` (`J_{20..45}` `C21=OPT` `ratio=1.0`, `4,096` + `13,824` chains = `W26`), RTX 4090 `Rank #1B` (`1.201e9` `k<=6` moves + `U_X` CP-SAT = `baseR5` `3.25881979`), and RTX 4090 `Rank #2` (`6.002e8` `d=6` & `1.563e8` `d=7` `±3 Cl(0,6)` `k<=8` moves = `1,109` & `3,686`, `0` edges). Zero Lean 4 Wave 27 PR triggered; all Stage 11 compute cleanly pruned.
11. **`research/stage12/` ([STAGE12_SYNTHESIS_REPORT.md](research/stage12/STAGE12_SYNTHESIS_REPORT.md) — Simultaneous Plans A1/A2/B/C With Live Cross-Pollination, Wall 25 Sealed):**
   - **Plan B (`b_01.md`, `b_02.md`):** Proved Theorems `1A–1D` (closing non-Shannon / Zhang–Yeung / Copy-Lemma polymatroids across $\overline{\Gamma^*}\to \bar\chi_f=3.5$), `2A–2D` (closing deg-$\ge 2$/Pfaffian/Grassmannian evaluators, complex border rank $\underline{R}\ge 3.5^d$, IS-3-tensors/$I_5$, Stanley–Reisner), `3A` (`d=4` box washout `d_crit=6.15`), & `4` (Galois `{1,2,3}`-complete hyperplanes hitting $f_{012}=0\%$ at $7^{d-1}$); unified all 4 tracks via the exact $\lambda_{\pm 3}=0$ Parseval–Lovász deficit identity (`1D+2D` bleed `32.8%`/`45.0%` on `1,109`/`3,686`) & `|L|\vartheta(Q_L)=\vartheta^d$.
   - **Plan A1 (`a1_01.md`, `a1_02.md`) & Plan A2 (`a2_01..03.md`):** Constructed zero-float verified non-`baseR5` discrete crystals (`d=6: 1,092` `k=1` breaking Wall 10's `1,091`, `1,078`, `1,032`; `d=7: 3,479`, `3,430`, `3,111`; `d=8: 11,319`, `8,849`), diagnosed the continuous torus $\det=10$ Moiré trap ($L_{10} = \frac{7}{10}\begin{pmatrix}3&1\\-1&3\end{pmatrix}\mathbb{Z}^2$, $d_{\min}=2.10>2.00$, $\gcd(10,7)=1$), and flattened `hw<=3` collapse (`0.7856->0.1707`) into disordered glass (`2,351`).
   - **Plan C (`c_01..03.md`):** Built complete `26,908`-orbit `108`-Atlas (`6/6` `4`-slice `57%`-melted CP-SAT UNSAT), proved `N=115` `#206` Period-2 monodromy (`MUS=2,10`), `Grid2401` `k=3` tube cliff (`108.30–108.79`), `N=112 Case III ((16^7)^4)` `F_1+s16` CP-SAT UNSAT (`1.02–4.85s`), & the `5+(d-5)` axis law (`d=4->7`).

---

## 3. Exact Surviving Frontiers (What Remains Open After 25 Sealed Walls)

Do **not** repeat any family inside Walls 1–25 (check [DEAD_ENDS_REGISTRY.md](DEAD_ENDS_REGISTRY.md) first; see [STAGE12_SYNTHESIS_REPORT.md](research/stage12/STAGE12_SYNTHESIS_REPORT.md) & [STAGE11_STAGE3_REPORT.md](research/stage11/STAGE11_STAGE3_REPORT.md)):

1. **`UB-1` (Stage 3 Compute PARKED):** Only an explicit non-quadratic $\eta_0 > 0$ `{0,1}` hard-core holonomy inequality simultaneously beating `p^*`, `Bernoulli`, `Trap 2` ($7^{0.92d}$), Hoffman `0.2109·7^d`, $S_{\mathrm{Ts}}$ ($\frac{6}{7}\cdot 3.5^d$), and Galois `{1,2,3}`-complete hyperplanes reopens compute.
2. **`UB-2` (`[GAP-UB2]` — Stage 3 Compute PARKED):** Only an explicit **non-conic, non-rank, non-polymatroidal** ($\notin \{\mathrm{GR}_m, \mathrm{AR}, \mathrm{EG}, \overline{\Gamma^*}\}$) $\boxtimes$-submultiplicative functional passing `W32.3` & Complement-Sacrifice Necessity (`M4`) reopens compute.
3. **`LB` (`[GAP-LB]` — Stage 3 Compute PARKED):** Requires a genuinely new explicit **non-periodic, non-`baseR5` prime-$d\ge 7$ algebraic witness** breaking both `1D+2D` `5+(d-5)` leakage (`effMult < 4.0`) and `maxF/M <= 0.72` simultaneously (`>= 1,198` at $d=6$, `>= 3,904` at $d=7$), or note $\Theta(C_7) = \vartheta(C_7)$ remains consistent with all known barriers.

---

## 4. Compute Infrastructure, Matmul-Replacement Framework & Frontier References

- **Local Machine Hardware & `.venv`:** AMD Ryzen 9 9950X (`32` threads, full AVX-512 incl. `avx512_vpopcntdq`); **NVIDIA RTX 4090 (`24,564 MiB` VRAM)** with CUDA 13.1 (`/usr/local/cuda/bin/nvcc -O3 -arch=sm_89`); Python `/home/callard/shannon/.venv/bin/python` (`numpy`, `scipy`, `sympy`, `cvxpy`, `pysat`/`Cadical195`, `ortools 9.15`, `CLARABEL`, `SCS`, `HIGHS`; PyTorch/CuPy/JAX are *not* installed — compile CUDA `.cu` directly with `nvcc`).
- **Bit-Sliced Balanced-Ternary `XOR + POPCOUNT` mod-$\mathbb{Z}/256\mathbb{Z}$ + Cayley–Dickson $E_8$/Icosian/`Cl(0,6)` Compute Multiplier ([LAB_CONSTITUTION.md](research/c7_frontier_v2/LAB_CONSTITUTION.md) Rule #7):**
  - Replace dense matrix multiplications over large discrete search spaces with two 64-bit bit-planes `(pos_bits, neg_bits)` evaluated via single-instruction `__popcll` (CUDA) / `avx512_vpopcntdq` (CPU) mod $\mathbb{Z}/256\mathbb{Z}$, paired with 64-way `Cl(0,6)`/$E_8$/Icosian basin moves:
  - CUDA reference: [c7_gpu_e8_master.cu](research/c7_frontier_v2/stage5/track1d_gpu_e8/c7_gpu_e8_master.cu) (`14.15 TOPS`, `33.99 Gverts/s`); full `282.5M`-vertex 10D ILS & bit-sliced `AND+POPCOUNT`: [ils10d.cu](research/c7_frontier_v2/stage6/exp6b1_d9_d10/gpu_hole_strike/ils10d.cu) and [prod_sa.cu](research/c7_frontier_v2/stage6/exp6b1_d9_d10/gpu_hole_strike/prod_sa.cu); standalone witness checkers: [verify_stage5_witness.py](research/c7_frontier_v2/stage5/audit/verify_stage5_witness.py) & [audit_6a1_6a2.py](research/c7_frontier_v2/stage6/audit/audit_6a1_6a2.py).
- **SpiralCore References (Read-Only Local Disk):**
  - Octonion / Fano-plane / `Cl(0,6)` signed transport & ternary FBS tree: `/home/callard/uor-codex/d32-role-src.dO1nHH/docs/geometry/spiralcore.md`
  - Kuramoto phase field, Bell tones, CA Rule 184, 3-adic carry & hidden-DOF Maxwell-demon PDFs: `/home/callard/.cargo/git/checkouts/spiralcore-210f6dd6d9e582b4/4ea98b9/references/` (`Spiralcore_Runtime.py`, `Field-based Correction To The Kuramoto Model At N 2.pdf`, `The extraction of work from hidden degrees of freedom.pdf`, `index.html`).
- **OpenAI Frontier Math Proofs Archive (Read-Only `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`):**
  - Index & catalogue: `CONTENTS.md` (`730` manuscripts, `375` families), `overview.tex`, `lean/`, `reasoning_traces/`.
  - Directly relevant `preprints/`: `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026`, `A-nine-dimensional-counterexample-to-Borsuks-covering-assertion-September-23-2026`, `A-sharp-Fourier-certificate-for-planar-circle-packing-September-23-2026`, `Exponential-PSD-rank-of-positively-shifted-matching-matrices-October-5-2026`, `The-entropy-photon-number-inequality-September-24-2026`, `Signed-tensor-densities-and-diagram-budgets-for-coordinate-sweeps-September-26-2026`, `VP-and-VNP-are-different-November-23-2026`, `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026`, plus `087` (Mahler & Gromov symplectic width 4) and `351` (Ricci flow).
- **Operational & Safety Guardrails:** Keep `ShannonC7/`, `paper/`, `arxiv_paper_c7_lower/`, `/mnt/nvme2tb/`, and `THEORY_LEDGER.md` read-only unless formalizing a verified breakthrough; zero `/tmp`; write unbuffered `.log` files; **never detach `PPID=1` GPU runs behind `swarm_wait` without a wakeup timer**.

---

## 5. Verification Commands (Lean 4 Kernel & Witnesses)

```bash
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 lake build
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 ./scripts/verify_axioms.sh --verbose
PYTHONDONTWRITEBYTECODE=1 bash verify/run_e2e.sh --self-test
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" PYTHONDONTWRITEBYTECODE=1 LEAN_NUM_THREADS=1 bash verify/run_e2e.sh --all --no-build
python3 -B research/c7_frontier_v2/stage5/audit/verify_stage5_witness.py --self-test
python3 -B research/c7_frontier_v2/stage6/audit/audit_6a1_6a2.py
```

See `RESULTS.md`, `PROJECT.md`, `BREAKTHROUGHS.md`, and `research/c7_frontier_v2/CORE_THEORY_MAP.md` for full details.
