# Shannon Capacity of the 7-Cycle ($\Theta(C_7)$) in Lean 4

Pure-kernel Lean `v4.32.2` / Mathlib `v4.32.2` formalization and live research repository for the Shannon capacity of `SimpleGraph.cycleGraph 7` (`propext`, `Classical.choice`, `Quot.sound` only; zero `sorry`, zero `native_decide`, zero `partial`).

> **2026-12-05 Update — Current Certified Frontier & New-LLM Onboarding:**  
> - **Current Lean 4 Lower Bound (`ShannonC7/Wave25Lower.lean`, `d = 330`):** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`  
> - **Read First:** [`HANDOFF.md`](HANDOFF.md) (complete map of all sessions, compute framework & external archives) · [`BREAKTHROUGHS.md`](BREAKTHROUGHS.md) · [`research/c7_frontier_v2/CORE_THEORY_MAP.md`](research/c7_frontier_v2/CORE_THEORY_MAP.md) (`Walls 1–16`) · [`research/c7_frontier_v2/stage6/STAGE6_SYNTHESIS.md`](research/c7_frontier_v2/stage6/STAGE6_SYNTHESIS.md) · [`research/c7_frontier_v2/LAB_CONSTITUTION.md`](research/c7_frontier_v2/LAB_CONSTITUTION.md) (incl. RTX 4090 bit-sliced ternary `XOR + POPCOUNT` mod `Z/256Z` compute multiplier).

## Live Research Dashboard

<!-- LIVE_STATS_START -->
*Last synced: `2026-11-30T00:31:00Z` | Toolchain: `leanprover/lean4:v4.32.2` (`Mathlib v4.32.2`) | Kernel Axioms: `{propext, Classical.choice, Quot.sound}` (`0` sorry, `0` native_decide)*

### Quick Links
- **Compiled Paper PDF:** [`paper/main.pdf`](paper/main.pdf) (`15` pages) · **LaTeX Source:** [`paper/main.tex`](paper/main.tex) · **arXiv Bundle:** [`paper/arxiv_source.tar.gz`](paper/arxiv_source.tar.gz)
- **Canonical Breakthrough Log:** [`BREAKTHROUGHS.md`](BREAKTHROUGHS.md) · **Dead-Ends Registry (Anti-Duplication Gate):** [`DEAD_ENDS_REGISTRY.md`](DEAD_ENDS_REGISTRY.md) · **Machine-Readable Stats:** [`stats.json`](stats.json) · **Full Theorem Summary:** [`RESULTS.md`](RESULTS.md)

### Live Asymptotic Corridor

| Problem | Certified Lower Bound (Tier I Lean 4) | Certified Upper Bound (Tier I Lean 4) | Width | Status vs. Prior Literature |
|---|---|---|---|---|
| **$\Theta(C_7)$** | **`3258839180620259 / 10^15`** (`3.258839180620259`, `d=330`, [`Wave25Lower.lean`](ShannonC7/Wave25Lower.lean)) | **`7*cos(pi/7)/(1+cos(pi/7))`** (`< 3317667207395 / 10^12`, `≈ 3.3176672073940958`) | `0.058828026774` | Beats `W2BLower` (`3.258838151`), Polak–Schrijver, BPZ v2 & Tandon |
| **$\Theta(\overline{C_7})$** | **`2036699207167477 / 10^15`** (`2.036699207167477`, `d=140`) | **`1 + sec(pi/7)`** (`≈ 2.109916264175`) | `~0.073334` | Strictly beats Bohman–Holzman (`17^(1/4) ≈ 2.030543185`) |

### Finite-Power Frontier (`α(C_7^⊠d)`) — Tier I (Lean 4) vs. Tier II (Exact-Integer)

| $d$ | Lean 4 Certified (Tier I) | Exact-Integer Frontier (Tier II) | Frontier Rate | Lean Declaration / Reference |
|---:|---|---|---:|---|
| 1 | `= 3` | `= 3` | `3.0000000000` | `alpha_c7_pow1` |
| 2 | `= 10` | `= 10` | `3.1622776602` | `alpha_c7_pow2` |
| 3 | `= 33` | `= 33` | `3.2075343300` | `alpha_c7_pow3` |
| 4 | `108 .. 114` | `108 .. 112` | `3.2237097955..3.253166` | `c7_pow4_sandwich` |
| 5 | `367 .. 399` | `367 .. 392` | `3.2578659668..3.301081` | `c7_pow5_sandwich` |
| 6 | `>= 1,109` | `>= 1,109` | `3.2172780133` | `c7_pow6_lower` |
| 7 | — | `>= 3,686` | `3.2286614602` | Tier II (exact witness 3,686) |
| 8 | `>= 12,119` | `>= 12,127` | `3.2394342693` | `c7_pow8_lower` |
| 9 | `>= 39,652` | `>= 39,660` | `3.2428590969` | `c7_pow9_lower` |
| 10 | `>= 134,753` | `>= 134,753` | `3.2580207373` | `c7_pow10_lower` |
| 11 | — | `>= 407,155` | `3.2357738516` | Tier II (Sprint 4 exact >=407,155) |
| 12 | — | `>= 1,352,834` | `3.2429260284` | Tier II (Sprint 4 exact >=1,352,834) |
| 13 | — | `>= 4,450,641` | `3.2465128063` | Tier II (Sprint 4 exact >=4,450,641) |
| 14 | — | `>= 14,555,236` | `3.2482109963` | Tier II (Sprint 4 exact >=14,555,236) |
| 15 | `>= 49,496,279` | `>= 49,496,279` | `3.2581532165` | `c7_pow15_lower` |
| 16 | `>= 150,928,469` | `>= 150,928,469` | `3.2446899074` | `c7_pow16_lower` |
| 17 | `>= 499,837,158` | `>= 499,837,158` | `3.2485966819` | `c7_pow17_lower` |
| 18 | `>= 1,638,223,423` | `>= 1,638,223,423` | `3.2501965007` | `c7_pow18_lower` |
| 19 | `>= 5,352,795,852` | `>= 5,352,795,852` | `3.2511017520` | `c7_pow19_lower` |
| 20 | `>= 18,184,254,657` | `>= 18,184,254,657` | `3.2582527857` | `c7_pow20_lower` |

### Recent Verified Milestones

| ID | Tier | Summary | Reference |
|---|---|---|---|
| `M15-TORUS-COMPL` | Tier I (Lean 4) | Continuous 7-torus open-cube equivalence (= alpha(C7^d) for all d>=1), Theta(C7 x C7^c)=7, alpha(C7^3 x C5)>=73, and upgraded d=140 C7^c lower record 2.036699207167477 | `ShannonC7/ContinuousTorusAndCatalytic.lean, ComplementLower.lean` |
| `M14-POW15TO19-CAT` | Tier I (Lean 4) | Pure-kernel certification of d=15..19 records (49,496,279 .. 5,352,795,852) plus catalytic separation alpha(C7^2 x C5) >= 23 > 10*sqrt(5) | `ShannonC7/Pow15to19Lower.lean` |
| `M13-ASYM-COP` | Tier I (Lean 4) | Asymmetric all-power copositive collapse (zero symmetry/cone/E2 assumptions): all k>=1 copositive forces Sym(M) in PSD or M in NN, whence F(C7)>=theta(C7) | `ShannonC7/ConicSubmultCollapse.lean` |
| `S5-LAS2-C7POW3-4` | Tier III (Audited SDP) | Restricted Las_2(C7^3) (m_orb=55) drops to ~34.4552 (rate 3.2540 < W2-B); B4 YJM proves 1+theta(C7^4[N_bar(0)])=121.152196 > theta(C7)^4 | `BREAKTHROUGHS.md` |
| `S5-BRAGG-ALNS-PT` | Tier II/III (Audited) | Z_7^d Bragg spectra (<1.9% in {0,3,4}^d), 30/30 ALNS slabs diff=+0, Keller(0,1,0)=6221, empty PT 902/2616, N+(C7^3)=theta^3 & non-conic closures | `BREAKTHROUGHS.md` |
| `M9-W2B` | Tier I (Lean 4) | d=660 J10^W2B + J15^W2B asymptotic lower record: 3.258838151461088 <= Theta(C7) (+0.000972 over Polak-Schrijver) | `ShannonC7/W2BLower.lean` |
| `M10-RECORDS` | Tier I (Lean 4) | Pure-kernel structural SepFamily records: alpha(C7^8)>=12,119, alpha(C7^9)>=39,652, alpha(C7^10)>=134,753, alpha(C7^20)>=18,184,254,657 | `ShannonC7/Pow8Lower.lean, Pow9Lower.lean, Pow20Lower.lean` |
| `M10-BARRIERS` | Tier I (Lean 4) | Pure-kernel universal obstructions: NonPerronBarrier, ComplementDuality, HigherOrderPartitionRank (m>=2, all fields), SheafAndSFTBarriers | `ShannonC7/NonPerronBarrier.lean et al.` |
| `M10-COMPL` | Tier I (Lean 4) | d=140 complement C7^c asymptotic lower record: 2.036581869953041 <= Theta(C7^c) > 17^(1/4) (Bohman-Holzman) | `ShannonC7/ComplementLower.lean` |
| `S4-FINITE-RECORDS` | Tier II (Exact-Int) | Sprint 4 relaxed QH/QV split-port records verified zero-float: d=8 (12,127), d=9 (39,660), d=11 (407,155), d=12 (1,352,834), d=13 (4,450,641), d=14 (14,555,236) | `BREAKTHROUGHS.md` |
| `S4-OBSTRUCTIONS` | Tier III (Analytic/Exact) | Closed 3 Sprint 4 cracks: Shor/Lasserre theta_+ collapse on Gamma19_P0, z000=0 domination on G10A.X (7^10 vertices), and Schatten/numerical-radius/Krein obstructions | `paper/main.pdf` |

- **Active Research Tracks:** Sprint 4 Cracks 1–3 (`CLOSED (Cracks 1-3 obstructed in Waves 1-2; 6 Tier-II finite-d records certified)`); Sprint 5 (`MILESTONE M15 CERTIFIED (Continuous 7-torus equivalence, Theta(C7 x C7^c)=7, catalytic C7^3 x C5 >= 73, and C7^c >= 2.036699207167477)`)
<!-- LIVE_STATS_END -->

## Certified Frontier (`ShannonC7/Main.lean`)

- **Main sandwich (`c7_shannonCapacity_sandwich`):**
  $$\frac{3258838151461088}{10^{15}} = 3.258838151461088 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} < \frac{3317667207395}{10^{12}}.$$
- **Lower-bound hierarchy (`c7_lower_hierarchy`, `c7_lower_hierarchy_extended`, `c7_lower_hierarchy_w2b`):**
  - `W2BLower.lean` (`d = 660`, `J₁₀^{W2B} + J₁₅^{W2B}`, `shannon_capacity_c7_lower_w2b`): `3258838151461088 / 10^15` (strictly surpasses `ParityPeakLower`, `TandonLower`, and external bundle `M_660`).
  - `ParityPeakLower.lean` (`d = 660`, `J₁₀^{++}`, `shannon_capacity_c7_lower_parity_peak`): `3258838085571675 / 10^15` (strictly surpasses `TandonLower` `c7_lower_m1`, external bundle `M_660` `3.258838060196527`, and M6's `3.258838060196637`).
  - `TandonLower.lean` (`d = 620`, `c7_lower_m1`): `3258835618853760 / 10^15` (strictly surpasses `PortfolioLower`, BPZ v2 `3.258827985920007`, and Tandon `3.258832620353266`).
  - `PortfolioLower.lean` (`d = 220`, `c7_lower_portfolio`): `3258827798879807 / 10^15`.
  - `FrontierLower.lean` (`d = 220`, `c7_lower_frontier`): `3258822357711717 / 10^15`.
- **Exact small powers & finite-power sandwiches:**
  - $\alpha(C_7) = 3$ (`alpha_c7_pow1`), $\alpha(C_7^{\boxtimes 2}) = 10$ (`alpha_c7_pow2`), $\alpha(C_7^{\boxtimes 3}) = 33$ (`alpha_c7_pow3`, `AlphaC7Cube.lean`).
  - $108 \le \alpha(C_7^{\boxtimes 4}) \le 114$ (`c7_pow4_sandwich`, `AlphaC7Quad.lean`).
  - $367 \le \alpha(C_7^{\boxtimes 5}) \le 399$ (`c7_pow5_sandwich`, `AlphaC7Quad.lean`).
  - $\alpha(C_7^{\boxtimes 6}) \ge 1{,}109$ (`alpha_c7_pow6_ge_1109`, `c7_pow6_lower`, `Pow6Lower.lean`).
  - $\alpha(C_7^{\boxtimes 8}) \ge 12{,}119$ (`alpha_c7_pow8_ge_12119`, `c7_pow8_lower`, `Pow8Lower.lean`).
  - $\alpha(C_7^{\boxtimes 9}) \ge 39{,}652$ (`alpha_c7_pow9_ge_39652`, `c7_pow9_lower`, `Pow9Lower.lean`).
  - $\alpha(C_7^{\boxtimes 10}) \ge 134{,}753$ (`alpha_c7_pow10_ge_134753`, `c7_pow10_lower`, `Pow20Lower.lean`).
  - $\alpha(C_7^{\boxtimes 20}) \ge 18{,}184{,}254{,}657$ (`alpha_c7_pow20_ge_18184254657`, `c7_pow20_lower`, `Pow20Lower.lean`).
- **Complement $\overline{C_7}$ (`ComplementLower.lean`, `c7_compl_sandwich`, `c7_compl_sandwich_gt_bh`):**
  - $\alpha(\overline{C_7}^{\boxtimes 5}) \ge 35$ (`alpha_c7_compl_pow5_ge_35`), and at `d = 140`:
    $$\frac{2036581869953041}{10^{15}} = 2.036581869953041 \;\le\; \Theta(\overline{C_7}) \;\le\; 1 + \sec(\pi/7)$$
    strictly surpassing Bohman–Holzman $17^{1/4}$ (`c7_compl_lower_gt_bh`).
- **Structural & barrier theorems (`StructuralBounds.lean`, `NonPerronBarrier.lean`, `ComplementDuality.lean`, `HigherOrderPartitionRank.lean`, `SheafAndSFTBarriers.lean`, `SlicePotentialBarrier.lean`, `MinrankLower.lean`, `AsymptoticSpectrumProbe.lean`):**
  - Exact odd-cycle squares $\alpha(C_{2k+1}^{\boxtimes 2}) = k^2 + \lfloor k/2 \rfloor$ (`oddCycle_pow2_indepNum`), fractional clique covers ($7/2$, $7/3$), complement Lovász & $\mathbb{Q}(\cos(\pi/7))$, torus packing & Rosenfeld blowups, Gilbert-32 $\vartheta' = 4 < \sqrt{20}$ (`gilbert32_schrijver_fails_submult`), Haemers-27 / Schläfli-27 Gate G3 (`haemers27_haemers_beats_lovasz`, `schlafli27_exact`, `haemers27_schlafli27_gate_g3`), and Bukh–Cox fractional Haemers (`fracHaemers_c7`, `lovaszThetaC7_lt_fracHaemers_c7`).
  - `NonPerronBarrier.lean`: `lovaszCubicPoly_irreducible`, `lovaszThetaC7_pow_not_perron`, `no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow` (proving $\vartheta(C_7)^d$ is never a Perron number for $d > 0$).
  - `ComplementDuality.lean`: `complement_duality_bottleneck` and `no_functional_le_lovasz_beats_c7` (any submultiplicative functional beating $\vartheta(C_7)$ on $C_7$ must exceed $\vartheta(\overline{C_7})$ on $\overline{C_7}$).
  - `HigherOrderPartitionRank.lean`: universal clique-tensor partition-rank and slice-rank collapse for every order $m \ge 2$ and every field $\mathbb{F}$ (`cliqueTensor_partitionRank_ge_minrank_algClosure`, `cliqueTensor_sliceRank_ge_minrank_algClosure`, `c7_pow2_cliqueTensor_partitionRank_ge_twelve`, `c7_pow3_cliqueTensor_partitionRank_ge_thirtyfive`).
  - `SheafAndSFTBarriers.lean`: cellular sheaf block-PSD collapse (`sheaf_block_psd_lovasz_collapse`), octonion non-associativity & $2I_3$ rank-2 witness (`octonion_nonassoc_witness`, `octonion_I3_in_O2_exact`), and $S = 2$ delayed-separation SFT collapse (`sft_two_state_perron_le_indepWeight`, `sft_two_state_min_row_sum_le_indepWeight`, `sft_two_state_charpoly_abs_le_indepWeight`).
  - `SlicePotentialBarrier.lean`: `1/2` cyclic slice-potential barrier (`slicePotential_barrier`, `c7_slicePotential_barrier`, `c7_slicePotential_barrier_pow3`).
  - `MinrankLower.lean`: universal-field Haemers minrank `>= 12` on $C_7^{\boxtimes 2}$ (`haemers_minrank_c7_pow2_ge_twelve`) and `>= 35` on $C_7^{\boxtimes 3}$ (`haemers_minrank_c7_pow3_ge_thirtyfive`); external bundle `THM-C7-09` `>= 36` LRAT certificate is **$\mathbb{F}_2$-only** (`search/upper/verify_lrat.py`).
  - `AsymptoticSpectrumProbe.lean`: `lovaszTheta_lexIndepBlowup` (Barrier B3), `projRank_c7_ge_seven_halves`, `c7_pow_schrijverTheta_eq` (Barrier B5), and `vrana_vt_simplex_collapse` (Barrier B2).
- **Open questions:** `OpenQuestion_StrictGap` and `OpenQuestion_ExactValue` remain open.

## Key Modules (`ShannonC7/`) & Paper (`paper/`)

- Core & upper theory: `Defs.lean`, `Fekete.lean`, `CycleC7.lean`, `Lovasz.lean`, `LovaszC7.lean`, `CubicBounds.lean`, `Haemers.lean`
- Finite-power upper bounds: `AlphaC7Cube.lean`, `FinitePowerUpper.lean`, `AlphaC7Quad.lean`
- Lower-bound engine & certificates: `TrieVerifier.lean`, `Decimal.lean`, `SmallPowers.lean`, `ValidTuple.lean`, `HeteroLayered.lean`, `FrontierLower.lean`, `PortfolioLower.lean`, `LayeredSubstLower.lean`, `TandonDataLower.lean`, `TandonLower.lean`, `J10ppDataLower.lean`, `ParityPeakDataLower.lean`, `ParityPeakLower.lean`, `W2BJ10Data.lean`, `W2BJ15Data.lean`, `W2BLower.lean`, `Pow6Lower.lean`, `Pow8Lower.lean`, `Pow9Lower.lean`, `Pow20Lower.lean`, `ComplementLower.lean`
- Structural & barrier library: `StructuralBounds.lean`, `NonPerronBarrier.lean`, `ComplementDuality.lean`, `HigherOrderPartitionRank.lean`, `SheafAndSFTBarriers.lean`, `SlicePotentialBarrier.lean`, `MinrankLower.lean`, `AsymptoticSpectrumProbe.lean`
- Public entrypoint & tests: `Main.lean`, `Tests/*.lean`
- Paper & cross-reference audit: `paper/main.tex`, `paper/refs.bib`, `paper/verify_paper.py`, `paper/arxiv_source.tar.gz`

## Verification Commands

```bash
# Full zero-warning build (serialized, 1 thread)
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 lake build

# 3-stage static hygiene + .olean freshness + trustLevel=0 C++ kernel replay
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 ./scripts/verify_axioms.sh --verbose

# Opaque-box E2E suite (18 self-tests + 164 E2E checks)
PYTHONDONTWRITEBYTECODE=1 bash verify/run_e2e.sh --self-test
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" PYTHONDONTWRITEBYTECODE=1 LEAN_NUM_THREADS=1 bash verify/run_e2e.sh --all --no-build

# Manuscript LaTeX, Lean cross-reference & exact numeric audit
PYTHONDONTWRITEBYTECODE=1 python3 -B paper/verify_paper.py

# Live research dashboard sync check
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/update_live_stats.py --check

# Independent witness verifiers
python3 -B search/lower/verify_witness.py --witness search/lower/witnesses/frontier_c7_d220_partgadget.json --verify-lean ShannonC7/FrontierLower.lean
python3 -B search/lower/verify_m1_tandon.py
python3 -B search/lower/verify_parity_peak.py --self-test --bundle-cert external/c7_proof_bundle/certificates/frontier_theorems_A_B_cert.json --witness search/lower/witnesses/winner_c5_nonunif.json
```

See `RESULTS.md` and `notes/progress.md` for complete theorem tables, honest barriers, and dead ends.
