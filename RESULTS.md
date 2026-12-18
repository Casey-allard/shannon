# Shannon Capacity of the 7-Cycle ($\Theta(C_7)$) — Verified Results Summary

**Public Lean 4 Entrypoint:** `ShannonC7/Main.lean` (`leanprover/lean4:v4.32.2`, `mathlib4@v4.32.2`)  
**Canonical Target Graph:** `SimpleGraph.cycleGraph 7` with textbook strong powers `strongPowPi` (`Fin d → Fin 7`)  
**Trusted Computing Base (TCB):** Pure Lean 4 kernel — axioms strictly $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$ (zero `sorry`, zero `admit`, zero `partial`, zero `native_decide`, zero `Lean.ofReduceBool`)

---

## 1. Open-Problem Status & Certified Sandwich

The unrestricted Shannon capacity and the question of equality with Lovász’s bound remain open. In the main Lean library, `c7_shannonCapacity_sandwich` combines the dimension-340 result `shannon_capacity_c7_lower_w26` and `c7_upper_lovasz`. [Core sandwich](ShannonC7/Main.lean)

$$\frac{3258840066218353}{10^{15}} = 3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} < \frac{3317667207395}{10^{12}}.$$

*Note on Stage 26 external-dependency checkpoints:* Subsequent dimension-700 constructions built on pinned external Ahmed/Sparks certificates and checked via standalone external Lean replays (not yet merged into `ShannonC7/`) are documented separately in [`README.md`](README.md) and [`research/05_exact_theta_stages/stage26_theta_c7/integration/RESEARCH_DECISION.md`](research/05_exact_theta_stages/stage26_theta_c7/integration/RESEARCH_DECISION.md) ([exact replay](research/05_exact_theta_stages/stage26_theta_c7/synth/cycle5_review/README.md) · [standalone bridge audit](research/05_exact_theta_stages/stage26_theta_c7/synth/cycle5_review/repository_kernel_report.json)). This file tracks the self-contained pure-kernel theorems built directly by `lake build` in `ShannonC7/Main.lean`. A solution to the exact-value problem requires a value characterized independently of the capacity, together with matching achievability and converse proofs.

---

## 2. Formally Certified Theorems in Lean 4 (Pure Kernel)

### 2.1 Core Theory & Fekete Limit
- **`shannonCapacity` & `strongPowPi`** (`ShannonC7/Defs.lean`): Textbook strong powers on `Fin d → V`, isomorphic to right-nested `strongPow` (`strongPowEquivPi`), and computable `C7` on `ZMod 7` isomorphic to `SimpleGraph.cycleGraph 7` (`c7IsoCycleGraph`).
- **`c7_shannonCapacity_tendsto`** (`ShannonC7/Fekete.lean`, `ShannonC7/Main.lean`): Fekete limit equivalence $\lim_{d \to \infty} \alpha(C_7^{\boxtimes d})^{1/d} = \Theta(C_7)$.

### 2.2 Upper Bounds, Galois Unattainability & Haemers / Structural Obstructions
- **`c7_upper_lovasz`** (`ShannonC7/LovaszC7.lean`): $\Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$, proved via a rank-4 Fourier sum-of-squares `LovaszCert` closed under Kronecker products (`LovaszCert.prod`, `LovaszCert.pow`).
- **`lovaszThetaC7_cubic` & `c7_upper_rational`** (`ShannonC7/CubicBounds.lean`): Minimal cubic $t^3 + 7t^2 - 49t + 49 = 0$ and zero-$\pi$ rational enclosure $\Theta(C_7) < 3317667207395 / 10^{12}$.
- **`c7_lovasz_unattainable`** (`ShannonC7/CubicBounds.lean`): For every $d \ge 1$, $\vartheta(C_7)^d \notin \mathbb{Q}$, hence $\alpha(C_7^{\boxtimes d})^{1/d} < \vartheta(C_7)$ strictly.
- **`shannonCapacity_le_haemers_rank` & `haemers_minrank_c7_ge_four`** (`ShannonC7/Haemers.lean`): General Haemers matrix-rank bound over any field $\mathbb{F}$, plus $\operatorname{minrank}_{\mathbb{F}}(C_7) \ge 4$.
- **Complement $\overline{C_7}$ & Odd-Cycle Generalizations** (`ShannonC7/Lovasz.lean`, `ShannonC7/LovaszC7.lean`, `ShannonC7/ComplementLower.lean`, `ShannonC7/Main.lean`):
  - `c5_shannonCapacity_eq_sqrt_five`: $\Theta(C_5) = \sqrt{5}$.
  - `oddCycle_upper_lovasz`: $\Theta(C_{2k+1}) \le \vartheta(C_{2k+1})$ for all $k \ge 1$.
  - `alpha_c7_compl_pow5_ge_35` & `c7_compl_lower_35`: $\alpha(\overline{C_7}^{\boxtimes 5}) \ge 35$ and $35^{1/5} \le \Theta(\overline{C_7})$ ($\approx 2.036168005$).
  - `c7_compl_lower_frontier` & `c7_compl_sandwich` ($d = 140$ `PartGadget` witness `complFrontierCard`, profile `(35, 1, 35, 26, 5, 4)`):
    $$\frac{2036699207167477}{1000000000000000} = 2.036699207167477 \;\le\; \Theta(\overline{C_7}) \;\le\; 1 + \sec(\pi/7),$$
    with `c7_compl_lower_gt_bh` / `c7_compl_sandwich_gt_bh` proving strict improvement over Bohman–Holzman (`17^(1/4) ≈ 2.030543185`) and `c7_compl_lower_gt_35` proving strict improvement over $35^{1/5}$.
- **Structural, Exact & Barrier Theorems** (`ShannonC7/StructuralBounds.lean` — 107 public declarations):
  - **General odd-cycle squares:** `oddCycle_pow2_indepNum` and `oddCycle_pow2_indepNum_eq_div` prove $\alpha(C_{2k+1}^{\boxtimes 2}) = k^2 + \lfloor k/2 \rfloor = \lfloor k(2k+1)/2 \rfloor$ for all $k \ge 1$ (`1, 5, 10, 18, 27` for $k=1..5$).
  - **Fractional clique cover, complement Lovász & $\mathbb{Q}(\cos(\pi/7))$:** `shannonCapacity_le_fracCliqueCoverNum`, `c7_fracCliqueCoverNum` ($7/2$), `c7_compl_fracCliqueCoverNum` ($7/3$), trig-free `c7_upper_fracCliqueCover` ($\Theta(C_7) \le 7/2$) & `c7_compl_upper_fracCliqueCover` ($\Theta(\overline{C_7}) \le 7/3$), `lovaszThetaC7_mul_compl` ($\vartheta(C_7)\vartheta(\overline{C_7}) = 7$), `c7_shannonCapacity_mul_compl_le` ($\Theta(C_7)\Theta(\overline{C_7}) \le 7$), and `lovaszThetaC7Compl_cubic`.
  - **Torus packing & blowups:** `c7Pow_volume_bound`, `c7Pow_isIndepSet_iff_linf_ge_two`, `c7_prod_compl_shannonCapacity_ge_seven` ($\Theta(C_7 \boxtimes \overline{C_7}) \ge 7$), `shannonCapacity_cliqueBlowup`, `shannonCapacity_disjointBlowup`, and Rosenfeld `k`-fold equivalence (`lexIndepBlowup_indepNum`).
  - **Asymptotic upper-bound barriers:** `gilbert32_schrijver_fails_submult` ($\vartheta'(G_{32})^2 = 16 < 20 \le \alpha(G_{32}^{\boxtimes 2})$ and $\vartheta'(G_{32}) = 4 < \sqrt{20} \le \Theta(G_{32})$), `haemers27_haemers_beats_lovasz` ($\Theta(H_{27}) \le 7 < 9 = \vartheta(H_{27})$), `schlafli27_exact` ($\alpha = \Theta = \vartheta = 3$), `haemers27_schlafli27_gate_g3` ($\Theta(H_{27})\Theta(S_{27}) \le 21 < 27$), and Bukh–Cox fractional Haemers `fracHaemers_c7` ($\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2$) + `lovaszThetaC7_lt_fracHaemers_c7` ($\vartheta(C_7) < \mathcal{H}_f^{\mathbb{F}}(C_7)$ over every field $\mathbb{F}$).
- **2-Cycle Slice-Potential Barrier (`ShannonC7/SlicePotentialBarrier.lean`):**
  - `slicePotential_barrier`, `slicePotential_barrier_two_mul`, `c7_slicePotential_barrier`, and exact tightness `halfCardPotential_le` prove that any 1D unanchored slice-potential bound on $C_p \boxtimes G$ satisfies $(p/2)\,\alpha(G) \le p\,\mu$, specializing via `c7_slicePotential_barrier_pow1..3` to the exact `21/2` ($10.5$), `35`, and `231/2` ($115.5$) barriers on $C_7, C_7^{\boxtimes 2}, C_7^{\boxtimes 3}$.
- **Universal Haemers Minrank Lower Bounds (`ShannonC7/MinrankLower.lean`):**
  - Over every field $\mathbb{F}$ (`[Field F]`), pure-kernel SAC refutations certify `haemers_minrank_c7_pow2_ge_twelve` ($\operatorname{minrank}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$, with `haemers_c7_pow2_exceeds_lovasz` proving $\vartheta(C_7)^2 < \operatorname{minrank}_{\mathbb{F}}(C_7^{\boxtimes 2})$) and `haemers_minrank_c7_pow3_ge_thirtyfive` ($\operatorname{minrank}_{\mathbb{F}}(C_7^{\boxtimes 3}) \ge 35$).
  - *(Scope note: `search/upper/verify_lrat.py` + `external/c7_proof_bundle/certificates/cnf_k3_f2_r35.cnf` also computationally verify via CaDiCaL LRAT that $\operatorname{minrank}_{\mathbb{F}_2}(C_7^{\boxtimes 3}) \ge 36$; this `>= 36` bound is `𝔽₂`-only, outside the Lean 4 kernel, and does NOT claim `>= 37`.)*
- **Strassen Asymptotic Spectrum & Non-Rank Barriers (`ShannonC7/AsymptoticSpectrumProbe.lean`):**
  - Formalizes Barrier B3 (`LovaszCert.lexIndepBlowup`, `lovaszTheta_lexIndepBlowup`: $\vartheta(G[\overline{K_s}]) = s\,\vartheta(G)$), Projective-Rank Bessel & Haemers obstruction (`ProjRep`, `projRank_ge_lovaszTheta`, `projRank_ge_fracHaemers`, `projRank_c7_ge_seven_halves`: $7/2 \le d/r$ on $C_7$), Barrier B5 (`pow_schrijverTheta_eq_of_nonneg_primal`, `c7_pow_schrijverTheta_eq`: $\vartheta'(C_7^{\boxtimes d}) = \vartheta(C_7)^d$), and Barrier B2 (`vrana_vt_simplex_collapse`: any $\operatorname{Aut}(G)$-invariant concave simplex functional on a vertex-transitive graph peaks at $P_{\text{unif}}$).
- **Non-Perron Barrier (`ShannonC7/NonPerronBarrier.lean`):**
  - `lovaszCubicPoly_irreducible`, `exists_lovaszCubic_root_lt_neg_eleven`, `lovaszThetaC7_pow_not_perron`, `lovaszThetaC7_not_perron`, and `no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow` prove that for every $d > 0$, $\vartheta(C_7)^d$ is not a Perron number and no integer matrix can have $\vartheta(C_7)^d$ as its dominant real eigenvalue.
- **Complement-Duality Bottleneck (`ShannonC7/ComplementDuality.lean`):**
  - `SubmultGraphFunctional`, `indepNum_c7_prod_compl_ge_seven`, `complement_duality_bottleneck`, `c7_compl_lovaszTheta_le`, `no_functional_le_lovaszC7Compl_beats_c7`, and `no_functional_le_lovasz_beats_c7` prove that any submultiplicative graph functional achieving $F(C_7) < \vartheta(C_7)$ is forced to satisfy $F(\overline{C_7}) > \vartheta(\overline{C_7})$; hence no submultiplicative functional dominated by `lovaszTheta` improves on $\vartheta(C_7)$.
- **Universal Higher-Order Partition-Rank & Slice-Rank Collapse (`ShannonC7/HigherOrderPartitionRank.lean`):**
  - `IsCliqueTensor`, `HasPartitionRankLe`, `HasSliceRankLe`, `cliqueTensor_partitionRank_le_minrank_infinite`, `cliqueTensor_partitionRank_ge_minrank_algClosure`, and `cliqueTensor_sliceRank_ge_minrank_algClosure` prove over every base field $\mathbb{F}$ and every tensor order $m \ge 2$ that partition rank and slice rank of any clique tensor collapse to at least $\operatorname{minrank}_{\overline{\mathbb{F}}}(G)$, specializing to `≥ 4` on $C_7$, `≥ 12` on $C_7^{\boxtimes 2}$, and `≥ 35` on $C_7^{\boxtimes 3}$ (`c7_cliqueTensor_partitionRank_ge_four`, `c7_pow2_cliqueTensor_partitionRank_ge_twelve`, `c7_pow3_cliqueTensor_partitionRank_ge_thirtyfive`).
- **Cellular Sheaf Block-PSD, Octonion, and $S=2$ SFT Barriers (`ShannonC7/SheafAndSFTBarriers.lean`):**
  - `sheaf_block_psd_lovasz_collapse` collapses any rank-$r$ block-PSD cellular sheaf certificate to $\vartheta(G) \le t$; `octonion_nonassoc_witness` and `octonion_I3_in_O2_exact` exhibit a rank-2 integer octonion factorization of $2 I_3$ impossible over any associative field; and `sft_two_state_perron_le_indepWeight`, `sft_two_state_min_row_sum_le_indepWeight`, and `sft_two_state_charpoly_abs_le_indepWeight` collapse every 2-state delayed-separation SFT spectral radius to $\le \alpha_w(\Gamma)$.
- **Universal $\otimes$-Closed & All-Power Copositive Collapse (`ShannonC7/ConicSubmultCollapse.lean`):**
  - `tensor_closed_copositive_collapse`, `conic_family_collapse_ge_lovasz`, and `conic_family_collapse_c7_ge_lovasz` prove that any conic family $\mathcal{K}_n \subseteq \mathcal{COP}_n$ containing $Z_{E_2} = 2I_2 - J_2$ and closed under $Z_{E_2} \otimes \cdot$ forces $\mathcal{K}_n \subseteq \mathcal{PSD}_n$, collapsing $F_{\mathcal{K}}(C_7) \ge \vartheta(C_7)$.
  - `tensor_power_copositive_iff` and `c7_fitting_all_tensor_powers_copositive_ge_lovasz` remove all cone axioms and $Z_{E_2}$ assumptions, proving for any real symmetric matrix $M$: $(\forall k \ge 1, M^{\otimes k} \in \mathcal{COP}) \iff M \in \mathcal{PSD} \cup \mathcal{NN}$, whence any fitting slack $Z = M - J$ of $C_7$ with all tensor powers copositive satisfies $\vartheta(C_7) \le t$.
  - `asymmetric_tensor_power_copositive_collapse` and `c7_asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz` drop even matrix symmetry (`M.IsSymm`), proving for **every** square matrix $M \in \mathbb{R}^{n\times n}$ that all-power copositivity of $M^{\otimes k}$ ($k \ge 1$) forces $\operatorname{Sym}(M) \in \mathcal{PSD}_n \lor M \in \mathcal{NN}_n$, collapsing arbitrary asymmetric fitting slacks on $C_7$ to $\vartheta(C_7) \le t$; `a3_psd_plus_nn_copositive` and `a3_kronecker_not_copositive` exhibit $A_3 \in \mathcal{PSD}_3 + \mathcal{NN}_3$ failing copositivity at $A_3 \otimes A_3$ ($-1/3 < 0$ on the simplex).
- **Continuous Real $7$-Torus Equivalence & Exact Catalytic Capacities (`ShannonC7/ContinuousTorusAndCatalytic.lean`):**
  - `circ7m_pow_indepNum_eq`, `circ7m_shannonCapacity_eq`, `circ7m_lovasz_upper`, and `continuous_torus7_exact_equivalence` prove that for every rational subgrid $G(7m, 2m-1)$ ($m \ge 1$) and for continuous open-`2` cube packings on $[0, 7)^d$, $\alpha_{\mathrm{cont}}(T_7^d; <2) = \alpha(C_7^{\boxtimes d})$ and $\Theta(G(7m, 2m-1)) = \Theta(C_7)$ for all $m, d \ge 1$.
  - `c7_prod_compl_shannonCapacity_eq_seven` proves exact $\Theta(C_7 \boxtimes \overline{C_7}) = 7$; `alpha_c7_prod_compl_sq_eq_fourteen` proves exact $\alpha(C_7 \boxtimes \overline{C_7}^{\boxtimes 2}) = 14$; `alpha_c7_prod_c9_ge_thirteen` proves $\alpha(C_7 \boxtimes C_9) \ge 13$; and `alpha_c7_pow3_prod_c5_ge_seventythree` proves $\alpha(C_7^{\boxtimes 3} \boxtimes C_5) \ge 73$.

### 2.3 Exact Finite Powers & Finite-Power Upper Bounds
| Power $d$ | Lean 4 Certified Result | Primary Declaration(s) |
|---:|---|---|
| 1 | $\alpha(C_7) = 3$ (exact) | `alpha_c7_pow1` |
| 2 | $\alpha(C_7^{\boxtimes 2}) = 10$ (exact) | `alpha_c7_pow2` |
| 3 | $\alpha(C_7^{\boxtimes 3}) = 33$ (exact) | `alpha_c7_pow3`, `alpha_c7_pow3_le` (`AlphaC7Cube.lean`) |
| 4 | $108 \le \alpha(C_7^{\boxtimes 4}) \le 114$ | `c7_pow4_sandwich`, `alpha_c7_pow4_ge`, `alpha_c7_pow4_le_114` (`AlphaC7Quad.lean`; baseline `≤ 115` in `FinitePowerUpper.lean`) |
| 5 | $367 \le \alpha(C_7^{\boxtimes 5}) \le 399$ | `c7_pow5_sandwich`, `alpha_c7_pow5_ge_367`, `alpha_c7_pow5_le_399` (`AlphaC7Quad.lean`; baseline `≤ 401` in `FinitePowerUpper.lean`) |
| 6 | $\alpha(C_7^{\boxtimes 6}) \ge 1{,}109$ | `alpha_c7_pow6_ge_1109`, `c7_pow6_lower` (`Pow6Lower.lean`) |
| 8 | $\alpha(C_7^{\boxtimes 8}) \ge 12{,}119$ | `alpha_c7_pow8_ge_12119`, `c7_pow8_lower` (`Pow8Lower.lean`) |
| 9 | $\alpha(C_7^{\boxtimes 9}) \ge 39{,}652$ | `alpha_c7_pow9_ge_39652`, `c7_pow9_lower` (`Pow9Lower.lean`) |
| 10 | $\alpha(C_7^{\boxtimes 10}) \ge 134{,}753$ | `alpha_c7_pow10_ge_134753`, `c7_pow10_lower` (`Pow20Lower.lean`) |
| 15 | $\alpha(C_7^{\boxtimes 15}) \ge 49{,}496{,}279$ | `alpha_c7_pow15_ge_49496279`, `c7_pow15_lower` (`Pow15to19Lower.lean`) |
| 16 | $\alpha(C_7^{\boxtimes 16}) \ge 150{,}928{,}469$ | `alpha_c7_pow16_ge_150928469`, `c7_pow16_lower` (`Pow15to19Lower.lean`) |
| 17 | $\alpha(C_7^{\boxtimes 17}) \ge 499{,}837{,}158$ | `alpha_c7_pow17_ge_499837158`, `c7_pow17_lower` (`Pow15to19Lower.lean`) |
| 18 | $\alpha(C_7^{\boxtimes 18}) \ge 1{,}638{,}223{,}423$ | `alpha_c7_pow18_ge_1638223423`, `c7_pow18_lower` (`Pow15to19Lower.lean`) |
| 19 | $\alpha(C_7^{\boxtimes 19}) \ge 5{,}352{,}795{,}852$ | `alpha_c7_pow19_ge_5352795852`, `c7_pow19_lower` (`Pow15to19Lower.lean`) |
| 20 | $\alpha(C_7^{\boxtimes 20}) \ge 18{,}184{,}254{,}657$ | `alpha_c7_pow20_ge_18184254657`, `c7_pow20_lower` (`Pow20Lower.lean`) |
| $C_7^{\boxtimes 2} \boxtimes C_5$ | $\alpha(C_7^{\boxtimes 2} \boxtimes C_5) \ge 23 > 10\sqrt{5}$ | `alpha_c7_pow2_prod_c5_ge_23`, `c7_pow2_prod_c5_lower` (`Pow15to19Lower.lean`) |
| $C_7 \boxtimes \overline{C_7}$ | $\Theta(C_7 \boxtimes \overline{C_7}) = 7$ (exact) | `c7_prod_compl_shannonCapacity_eq_seven` (`ContinuousTorusAndCatalytic.lean`) |
| $C_7 \boxtimes \overline{C_7}^{\boxtimes 2}$ | $\alpha(C_7 \boxtimes \overline{C_7}^{\boxtimes 2}) = 14$ (exact) | `alpha_c7_prod_compl_sq_eq_fourteen` (`ContinuousTorusAndCatalytic.lean`) |
| $C_7 \boxtimes C_9$ | $\alpha(C_7 \boxtimes C_9) \ge 13$ | `alpha_c7_prod_c9_ge_thirteen` (`ContinuousTorusAndCatalytic.lean`) |
| $C_7^{\boxtimes 3} \boxtimes C_5$ | $\alpha(C_7^{\boxtimes 3} \boxtimes C_5) \ge 73$ | `alpha_c7_pow3_prod_c5_ge_seventythree` (`ContinuousTorusAndCatalytic.lean`) |
| $4 \to 5$ | $\alpha(C_7^{\boxtimes 4}) \le k \implies \alpha(C_7^{\boxtimes 5}) \le \lfloor 7k/2 \rfloor$ | `alpha_c7_pow5_le_of_pow4`, `alpha_c7_pow5_le_392_of_pow4_le_112`, `alpha_c7_pow5_le_388_of_pow4_le_111` |

`AlphaC7Quad.lean` certifies `alpha_c7_pow4_le_114` and `alpha_c7_pow5_le_399` in the pure Lean 4 kernel via the 33-band `c7QuadIsoPi` reduction, `BitStream60` SWAR CSP (`checkCspBS_sound`), and Orbit `#206` (`|Stab|=3`) dihedral symmetry (`QuadSlices.pop_le_114`).

### 2.4 Pure-Kernel Lower-Bound Hierarchy (`d = 220` to `d = 660`)
- **`FrontierLower.lean` (`d = 220`):** `c7_lower_num = 3258822357711717`, `c7_lower_den = 1000000000000000`, `c7_lower_frontier` (`3.258822357711717`, 113-digit `frontierCard` via 11-node `PartGadget` `prodXupg1` DAG).
- **`PortfolioLower.lean` (`d = 220`):** `c7_portfolio_num = 3258827798879807`, `c7_portfolio_den = 1000000000000000`, `c7_lower_portfolio` (`3.258827798879807`, 113-digit `portfolioCard` via `upg1FreeJ` + `Γ₆^⊠3`/`Γ₆^⊠4`), strictly beating `c7_lower_frontier` (`c7_lower_portfolio_gt_frontier`).
- **`TandonLower.lean` (`d = 620`, M1 Record):** Combining `LayeredSubstLower.lean`, `TandonDataLower.lean`, `HetLeftInput` / `Realisation.hetGao`, in-kernel certificates `C₁ = 27,488`, `C₂ = 12,839,823`, `C₄ = 841,760,069,965,664`, and `K4a(S3b(R40_s0, R65_s1, R50_s2)^4)` constructs a 319-digit independent set `m620Card` in $C_7^{\boxtimes 620}$, proving `c7_lower_m1` (`3258835618853760 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`), `c7_lower_m1_gt_portfolio`, `c7_lower_m1_gt_bpz_v2`, `c7_lower_m1_gt_tandon`, and `c7_lower_m1_sharp`.
- **`ParityPeakLower.lean` (`d = 660`, M7 `J₁₀^{++}`):** Building on `TandonLower.lean`, `ParityPeakDataLower.lean`, and `J10ppDataLower.lean`, certifies the `134,753`-vertex `J₁₀^{++}` parity-peak core via `90` pairwise-separated rectangles (`C₁ = 27,488`, `J10pp_in = 107,265`, `C₂ = 12,839,823`, `C₃ = 14,046,705`, `C₄ = 842,152,880,291,812`, `C₅ = 44,533,418,777,857,086,691,200`) under uniform `T₅` inside `K4a(S3b(R35_B, R70_B, R60_B)^4)` to construct a 339-digit independent set `m660Card` in $C_7^{\boxtimes 660}$, proving:
  - `c7_lower_num_parity_peak = 3258838085571675`, `c7_lower_den_parity_peak = 1000000000000000`
  - `shannon_capacity_c7_lower_parity_peak`: `3258838085571675 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)` (`3.258838085571675`)
  - `c7_lower_parity_peak_gt_m1`, `c7_lower_parity_peak_gt_bundle_m660` (strictly beating the external bundle's uniform `3.258838060196527` `M_660` and M6's `3.258838060196637`), and `c7_lower_parity_peak_sharp`, unified in `Main.c7_lower_hierarchy_extended`.
- **`W2BLower.lean` (`d = 660`, M9 `J₁₀^{W2B} + J₁₅^{W2B}` Certified Record):** Building on `ParityPeakLower.lean`, `W2BJ10Data.lean`, and `W2BJ15Data.lean`, upgrades both cores simultaneously: `J₁₀^{W2B}` (`134,753` vertices via `86` `st₁₀`-split pairwise-separated 5D×5D rectangles, `C₁ = 27,488`, `p₁ = 104,785`, `p₃ = 2,480`, `C₃ = 14,046,885`, `C₄ = 842,153,256,554,016`, `C₅ = 44,533,437,908,687,626,600,716` under uniform `T₅`) plus the `Γ₁₅`-partitioned `J₁₅^{W2B}` (`339` triples over `15` `G₁₅` sets summing to `49,496,279` vertices with clean count `12,843,088` under `(T₀, T₄, T₄)`), constructing the 339-digit witness `m660Card_w2b` in $C_7^{\boxtimes 660}$ and proving:
  - `c7_lower_num_w2b = 3258838151461088`, `c7_lower_den_w2b = 1000000000000000`
  - `shannon_capacity_c7_lower_w2b`: `3258838151461088 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)` (`3.258838151461088`)
  - `c7_lower_w2b_gt_parity_peak` (strictly beating `ParityPeakLower` `3.258838085571675`) and `c7_lower_w2b_sharp`, unified in `Main.c7_lower_hierarchy_w2b`.

---

## 3. External Literature Benchmarks, Computational Context & Honest Barriers

For historical and literature context, external benchmarks stood at:

| Benchmark | Power $d$ | Reported Bound | Status vs. `ShannonC7/Main.lean` |
|---|---:|---:|---|
| Buys, Polak & Zuiddam v2 (Aug 10, 2026) | 500 | `3.258827985920007` | External literature benchmark (strictly surpassed by `c7_lower_m1_gt_bpz_v2` and `shannon_capacity_c7_lower_w2b`) |
| Ravi Tandon preprint (Aug 31, 2026) | 500 | `3.258832620353266` | External literature benchmark (strictly surpassed by `c7_lower_m1_gt_tandon` and `shannon_capacity_c7_lower_w2b`) |
| External `c7_proof_bundle` (`M_660`, uniform `C_5`) | 660 | `3.258838060196527` | Landed in `external/c7_proof_bundle/`; strictly surpassed by `c7_lower_parity_peak_gt_bundle_m660` and `shannon_capacity_c7_lower_w2b` |

Detailed computational findings, unformalized C++/SAT results, Wave 2 (`W2-A..D` + `consult_geodesic`) explorations, and honest negative/barrier results are consolidated in **`docs/notes/RESEARCH_BREAKTHROUGHS.md`**, as well as:
- **`search/lower/LOWER_RESEARCH_REPORT.md` & `search/lower/M1_SEARCH_NOTES.md`:** Document `d=660` `W2BLower` (`3258838151461088 / 10^15`), `ParityPeakLower` (`J₁₀^{++}` & `M6.1`), `Pow6Lower` (`1,109`), `d=620` `c7_lower_m1` (`verify_m1_tandon.py`), `PartGadget`/`PortfolioLower`, and explored dead ends (64.5M `Aut(C_7^5)` 10D `T'` scan max `27,480`; 282.5M-vertex 10D `0`/`1`-tight swap scan with `0` `(1,2)`-swaps beyond `C₁=27,488`; Track S1 5D probes capped at `314`/`322`/`367`; `Γ_Q^⊠2` exact CP-SAT `= 134,689 < 134,753`; `S3b` `O=0` collapse; `7^k` BMRRST wall; Wave 2 `W2-A` `d=8`/`uor-r4` geometric limits and `W2-B` closed extensions).
- **Wave 2 unformalized computational exploration (outside Lean 4):** Separate `Γ_fine` (unformalized `3.2604062`) and `Γ_15` (`3.2604014`) finite-level template relaxations, as well as a Wave 2 `W2-D` upper-bound exploratory number (`3.266129`), remain unformalized outside Lean 4 with all `14` Wave 2 `W2-D` upper-bound probes (`Barriers B11–B15`) yielding `0/14` formalizable improvements below $\vartheta(C_7)$ (`docs/notes/RESEARCH_BREAKTHROUGHS.md`).
- **`search/upper/UPPER_RESEARCH_REPORT.md`, `search/upper/M6_3_UPPER_REPORT.md` & `docs/notes/RESEARCH_BREAKTHROUGHS.md`:** Document `AlphaC7Cube` (`= 33`), `AlphaC7Quad` (`≤ 114`, `≤ 399` in Lean kernel), unformalized C++/SAT computational results (outside Lean 4 kernel: `n113_solver.cpp` exhaustive refutation of $N=113$ with `0` unresolved across `2,032` checkpoints giving unformalized $\alpha(C_7^{\boxtimes 4}) \le 112$ and $\alpha(C_7^{\boxtimes 5}) \le 392$; CaDiCaL UNSAT $\operatorname{minrk}_{\mathbb{F}_3}(C_7^{\boxtimes 2}) \ge 13$; $\alpha(C_5 \boxtimes C_7^{\boxtimes 4}) \le 269$), plus honest analytic barriers (Bukh–Cox $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k}) \ge \lceil (7/2)^k \rceil$, Barriers B1–B15 across `49` obstruction-gated evaluations with `0` breakthroughs `< \vartheta(C_7)`, and `consult_geodesic` closure of Ihara-zeta/`SPD(n)` geodesic shortcuts).

---

## 4. Independent Verification & Reproducibility

```bash
# 1. Build entire library (0 errors, 0 warnings)
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 lake build

# 2. Run 3-stage static hygiene + .olean freshness + trustLevel=0 C++ kernel replay & axiom audit
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 ./scripts/verify_axioms.sh --verbose

# 3. Verify lower-bound witnesses (d=220 FrontierLower, d=620 TandonLower, d=660 ParityPeakLower)
python3 -B search/lower/verify_witness.py --self-test
python3 -B search/lower/verify_witness.py \
  --witness search/lower/witnesses/frontier_c7_d220_partgadget.json \
  --verify-lean ShannonC7/FrontierLower.lean
python3 -B search/lower/verify_m1_tandon.py
python3 -B search/lower/verify_parity_peak.py --self-test \
  --bundle-cert external/c7_proof_bundle/certificates/frontier_theorems_A_B_cert.json \
  --witness search/lower/witnesses/winner_c5_nonunif.json

# 4. Run full opaque-box 4-tier E2E suite (164 tests) & isolated self-tests (18 suites)
PYTHONDONTWRITEBYTECODE=1 bash verify/run_e2e.sh --self-test
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" PYTHONDONTWRITEBYTECODE=1 LEAN_NUM_THREADS=1 bash verify/run_e2e.sh --all --no-build

# 5. Verify papers/paper/main.tex & arxiv_source.tar.gz cross-references and exact numbers
PYTHONDONTWRITEBYTECODE=1 python3 -B papers/paper/verify_paper.py
```

## 5. Manuscript & Cross-Reference Artifact (`papers/paper/`)
- **`papers/paper/main.tex` & `papers/paper/refs.bib`**: Full LaTeX manuscript documenting the certified $\Theta(C_7)$ bounds, finite-power records (`d = 1..6, 8, 9, 10, 20`), universal obstruction taxonomy, and Theorem-to-Lean cross-reference table.
- **`papers/paper/verify_paper.py`**: Automated audit verifying LaTeX syntax, `\ref`/`\cite` integrity, Lean declaration existence in `ShannonC7/`, and exact numeric consistency.
- **`papers/paper/arxiv_source.tar.gz`**: Self-contained arXiv source bundle (`papers/paper/ARXIV_README.md`, `papers/paper/Makefile`).
