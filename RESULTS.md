# Shannon Capacity of the 7-Cycle ($\Theta(C_7)$) — Verified Results Summary

**Public Lean 4 Entrypoint:** `ShannonC7/Main.lean` (`leanprover/lean4:v4.32.2`, `mathlib4@v4.32.2`)  
**Canonical Target Graph:** `SimpleGraph.cycleGraph 7` with textbook strong powers `strongPowPi` (`Fin d → Fin 7`)  
**Trusted Computing Base (TCB):** Pure Lean 4 kernel — axioms strictly $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$ (zero `sorry`, zero `admit`, zero `partial`, zero `native_decide`, zero `Lean.ofReduceBool`)

---

## 1. Open-Problem Status & Certified Sandwich

The exact Shannon capacity $\Theta(C_7)$ remains an open problem. No proof in this repository determines an exact value for $\Theta(C_7)$ or proves $\Theta(C_7) < \vartheta(C_7)$; both questions are stated formally as `OpenQuestion_StrictGap` and `OpenQuestion_ExactValue` in `ShannonC7/Main.lean`.

Our pure-kernel Lean 4 formalization proves the certified sandwich (`c7_shannonCapacity_sandwich` via `shannon_capacity_c7_lower_parity_peak` and `c7_upper_lovasz`, plus `c7_upper_rational`):

$$\frac{3258838060196637}{1000000000000000} = 3.258838060196637 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} < \frac{3317667207395}{1000000000000}.$$

The remaining strict gap between our certified `d = 660` lower bound `3.258838060196637` and Lovász's upper bound $\vartheta(C_7) \approx 3.317667207394$ has width approximately `0.05882915`.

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
  - `c7_compl_lower_frontier` & `c7_compl_sandwich` ($d = 140$ `PartGadget` witness `complFrontierCard`):
    $$\frac{2036581869953041}{1000000000000000} = 2.036581869953041 \;\le\; \Theta(\overline{C_7}) \;\le\; 1 + \sec(\pi/7),$$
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

### 2.3 Exact Finite Powers & Finite-Power Upper Bounds
| Power $d$ | Lean 4 Certified Result | Primary Declaration(s) |
|---:|---|---|
| 1 | $\alpha(C_7) = 3$ (exact) | `alpha_c7_pow1` |
| 2 | $\alpha(C_7^{\boxtimes 2}) = 10$ (exact) | `alpha_c7_pow2` |
| 3 | $\alpha(C_7^{\boxtimes 3}) = 33$ (exact) | `alpha_c7_pow3`, `alpha_c7_pow3_le` (`AlphaC7Cube.lean`) |
| 4 | $108 \le \alpha(C_7^{\boxtimes 4}) \le 114$ | `c7_pow4_sandwich`, `alpha_c7_pow4_ge`, `alpha_c7_pow4_le_114` (`AlphaC7Quad.lean`; baseline `≤ 115` in `FinitePowerUpper.lean`) |
| 5 | $367 \le \alpha(C_7^{\boxtimes 5}) \le 399$ | `c7_pow5_sandwich`, `alpha_c7_pow5_ge_367`, `alpha_c7_pow5_le_399` (`AlphaC7Quad.lean`; baseline `≤ 401` in `FinitePowerUpper.lean`) |
| $4 \to 5$ | $\alpha(C_7^{\boxtimes 4}) \le k \implies \alpha(C_7^{\boxtimes 5}) \le \lfloor 7k/2 \rfloor$ | `alpha_c7_pow5_le_of_pow4`, `alpha_c7_pow5_le_392_of_pow4_le_112`, `alpha_c7_pow5_le_388_of_pow4_le_111` |

`AlphaC7Quad.lean` certifies `alpha_c7_pow4_le_114` and `alpha_c7_pow5_le_399` in the pure Lean 4 kernel via the 33-band `c7QuadIsoPi` reduction, `BitStream60` SWAR CSP (`checkCspBS_sound`), and Orbit `#206` (`|Stab|=3`) dihedral symmetry (`QuadSlices.pop_le_114`).

### 2.4 Pure-Kernel Lower-Bound Hierarchy (`d = 220` to `d = 660`)
- **`FrontierLower.lean` (`d = 220`):** `c7_lower_num = 3258822357711717`, `c7_lower_den = 1000000000000000`, `c7_lower_frontier` (`3.258822357711717`, 113-digit `frontierCard` via 11-node `PartGadget` `prodXupg1` DAG).
- **`PortfolioLower.lean` (`d = 220`):** `c7_portfolio_num = 3258827798879807`, `c7_portfolio_den = 1000000000000000`, `c7_lower_portfolio` (`3.258827798879807`, 113-digit `portfolioCard` via `upg1FreeJ` + `Γ₆^⊠3`/`Γ₆^⊠4`), strictly beating `c7_lower_frontier` (`c7_lower_portfolio_gt_frontier`).
- **`TandonLower.lean` (`d = 620`, M1 Record):** Combining `LayeredSubstLower.lean`, `TandonDataLower.lean`, `HetLeftInput` / `Realisation.hetGao`, in-kernel certificates `C₁ = 27,488`, `C₂ = 12,839,823`, `C₄ = 841,760,069,965,664`, and `K4a(S3b(R40_s0, R65_s1, R50_s2)^4)` constructs a 319-digit independent set `m620Card` in $C_7^{\boxtimes 620}$, proving `c7_lower_m1` (`3258835618853760 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`), `c7_lower_m1_gt_portfolio`, `c7_lower_m1_gt_bpz_v2`, `c7_lower_m1_gt_tandon`, and `c7_lower_m1_sharp`.
- **`ParityPeakLower.lean` (`d = 660`, M6.1 World Record):** Building on `TandonLower.lean` and `ParityPeakDataLower.lean`, applies the non-uniform 5D automorphism block `T₄ × T₄ × T₅` on the first 15D factor of the parity-peak `C₅` (`d = 45`, `J45pp_out_card = 44503522727863088449703`, plus `X15_out_sub_card = 14045805`) and `K4a(S3b(R35_B, R70_B, R60_B)^4)` to construct a 339-digit independent set `m660Card` in $C_7^{\boxtimes 660}$, proving:
  - `c7_lower_num_parity_peak = 3258838060196637`, `c7_lower_den_parity_peak = 1000000000000000`
  - `shannon_capacity_c7_lower_parity_peak`: `3258838060196637 / 1000000000000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)` (`3.258838060196637`)
  - `c7_lower_parity_peak_gt_m1`, `c7_lower_parity_peak_gt_bundle_m660` (strictly beating the external bundle's uniform `3.258838060196527` `M_660`), and `c7_lower_parity_peak_sharp`, unified in `Main.c7_lower_hierarchy_extended`.

---

## 3. External Literature Benchmarks, Computational Context & Honest Barriers

For historical and literature context, external benchmarks stood at:

| Benchmark | Power $d$ | Reported Bound | Status vs. `ShannonC7/Main.lean` |
|---|---:|---:|---|
| Buys, Polak & Zuiddam v2 (Aug 10, 2026) | 500 | `3.258827985920007` | External literature benchmark (strictly surpassed by `c7_lower_m1_gt_bpz_v2` and `shannon_capacity_c7_lower_parity_peak`) |
| Ravi Tandon preprint (Aug 31, 2026) | 500 | `3.258832620353266` | External literature benchmark (strictly surpassed by `c7_lower_m1_gt_tandon` and `shannon_capacity_c7_lower_parity_peak`) |
| External `c7_proof_bundle` (`M_660`, uniform `C_5`) | 660 | `3.258838060196527` | Landed in `external/c7_proof_bundle/`; strictly surpassed by `c7_lower_parity_peak_gt_bundle_m660` |

Detailed computational findings and honest negative/barrier results are documented in:
- **`search/lower/LOWER_RESEARCH_REPORT.md` & `search/lower/M1_SEARCH_NOTES.md`:** Document `d=660` `ParityPeakLower` (`verify_parity_peak.py`, `winner_c5_nonunif.json`), `d=620` `c7_lower_m1` (`verify_m1_tandon.py`), `PartGadget`/`PortfolioLower`, and explored dead ends (64.5M `Aut(C_7^5)` 10D `T'` scan max `27,480`; 282.5M-vertex 10D `0`/`1`-tight swap scan with `0` improvements beyond `C₁=27,488`; Track S1 5D probes capped at `314`/`322`/`367`; `Γ_Q^⊠2` exact CP-SAT `= 134,689 < 134,753`; asymmetric `K4a` polish). Complement search (`search/lower/compl_*`) records exact $\alpha(\overline{C_7}^{\boxtimes 3}) = 8$, $\alpha(\overline{C_7}^{\boxtimes 4}) \in \{17, 18\}$ open, $\alpha(\overline{C_7}^{\boxtimes 5}) \ge 35$ (`36..41` open), and $d=6,7$ lower leads (`70`, `140`).
- **`search/upper/UPPER_RESEARCH_REPORT.md` & `search/upper/M6_3_UPPER_REPORT.md`:** Document `AlphaC7Cube` (`= 33`), `AlphaC7Quad` (`≤ 114`, `≤ 399`), plus honest barriers:
  - **M2_U1 Symmetrized SDPs:** `(ℤ/7ℤ)^d ⋊ B_d` Bose–Mesner, `Las_1 + N_+ + RLT` (`115.50000001` at $d=4$, `401.94266451` at $d=5$), `S_3`-invariant `Las_{1.5}` (`115.50000158` at $d=4$, `401.94277612` at $d=5$), and `R_o`-anchored `Las_1` (`14/14` runs pinned at `115.000000`, dual UB `≥ 115.00002422`; `86,696`-cut stress test `115.00003087`).
  - **M2_U2 Window-CSP & M5.1 Status:** Raw 33-band window-CSP hit a combinatorial wall on $N=114$ (`4,178,974` partial splits in 60s) and $N=113$ (`25,126,964` splits in 60s). In M5.1, augmenting with a 3-slice transverse trace filter `T_3` + 4D `Grid2401` Farkas discharging computationally refuted $N=114$ (`4.41s` in scratch C++), while 15-shard Lean certificate generation was paused in favor of Track C (`N=113 → 112`) research; thus $\alpha(C_7^{\boxtimes 4}) \le 114$ remains the Lean-certified upper bound (and $\alpha(C_7^{\boxtimes 4}) \le 113, 112$ remain unformalized / open in Lean).
  - **M2_U3 & M6.3 Asymptotic Probes (`m6_3_consolidated_results.json`):** `23/23` candidates in `obstruction_testbed.py` and `9/9` Strassen-spectrum / CQ Rényi / Wang–Duan / NPA / blowup / matrix-dual probes in M6.3 (`7 FULL_PASS`, `2 FAIL`, `0` breakthroughs `< \vartheta(C_7)`).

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
```
