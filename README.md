# Shannon Capacity of the 7-Cycle ($\Theta(C_7)$) in Lean 4

Pure-kernel Lean `v4.32.2` / Mathlib `v4.32.2` formalization of the Shannon capacity of `SimpleGraph.cycleGraph 7` (`propext`, `Classical.choice`, `Quot.sound` only; zero `sorry`, zero `native_decide`, zero `partial`).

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
- **Complement $\overline{C_7}$ (`ComplementLower.lean`, `c7_compl_sandwich`, `c7_compl_sandwich_gt_bh`):**
  - $\alpha(\overline{C_7}^{\boxtimes 5}) \ge 35$ (`alpha_c7_compl_pow5_ge_35`), and at `d = 140`:
    $$\frac{2036581869953041}{10^{15}} = 2.036581869953041 \;\le\; \Theta(\overline{C_7}) \;\le\; 1 + \sec(\pi/7)$$
    strictly surpassing Bohman–Holzman $17^{1/4}$ (`c7_compl_lower_gt_bh`).
- **Structural & barrier theorems (`StructuralBounds.lean`, `SlicePotentialBarrier.lean`, `MinrankLower.lean`, `AsymptoticSpectrumProbe.lean`):**
  - Exact odd-cycle squares $\alpha(C_{2k+1}^{\boxtimes 2}) = k^2 + \lfloor k/2 \rfloor$ (`oddCycle_pow2_indepNum`), fractional clique covers ($7/2$, $7/3$), complement Lovász & $\mathbb{Q}(\cos(\pi/7))$, torus packing & Rosenfeld blowups, Gilbert-32 $\vartheta' = 4 < \sqrt{20}$ (`gilbert32_schrijver_fails_submult`), Haemers-27 / Schläfli-27 Gate G3 (`haemers27_haemers_beats_lovasz`, `schlafli27_exact`, `haemers27_schlafli27_gate_g3`), and Bukh–Cox fractional Haemers (`fracHaemers_c7`, `lovaszThetaC7_lt_fracHaemers_c7`).
  - `SlicePotentialBarrier.lean`: `1/2` cyclic slice-potential barrier (`slicePotential_barrier`, `c7_slicePotential_barrier`, `c7_slicePotential_barrier_pow3`).
  - `MinrankLower.lean`: universal-field Haemers minrank `>= 12` on $C_7^{\boxtimes 2}$ (`haemers_minrank_c7_pow2_ge_twelve`) and `>= 35` on $C_7^{\boxtimes 3}$ (`haemers_minrank_c7_pow3_ge_thirtyfive`); external bundle `THM-C7-09` `>= 36` LRAT certificate is **$\mathbb{F}_2$-only** (`search/upper/verify_lrat.py`).
  - `AsymptoticSpectrumProbe.lean`: `lovaszTheta_lexIndepBlowup` (Barrier B3), `projRank_c7_ge_seven_halves`, `c7_pow_schrijverTheta_eq` (Barrier B5), and `vrana_vt_simplex_collapse` (Barrier B2).
- **Open questions:** `OpenQuestion_StrictGap` and `OpenQuestion_ExactValue` remain open.

## Key Modules (`ShannonC7/`)

- Core & upper theory: `Defs.lean`, `Fekete.lean`, `CycleC7.lean`, `Lovasz.lean`, `LovaszC7.lean`, `CubicBounds.lean`, `Haemers.lean`
- Finite-power upper bounds: `AlphaC7Cube.lean`, `FinitePowerUpper.lean`, `AlphaC7Quad.lean`
- Lower-bound engine & certificates: `TrieVerifier.lean`, `Decimal.lean`, `SmallPowers.lean`, `ValidTuple.lean`, `HeteroLayered.lean`, `FrontierLower.lean`, `PortfolioLower.lean`, `LayeredSubstLower.lean`, `TandonDataLower.lean`, `TandonLower.lean`, `J10ppDataLower.lean`, `ParityPeakDataLower.lean`, `ParityPeakLower.lean`, `W2BJ10Data.lean`, `W2BJ15Data.lean`, `W2BLower.lean`, `Pow6Lower.lean`, `ComplementLower.lean`
- Structural & barrier library: `StructuralBounds.lean`, `SlicePotentialBarrier.lean`, `MinrankLower.lean`, `AsymptoticSpectrumProbe.lean`
- Public entrypoint & tests: `Main.lean`, `Tests/*.lean`

## Verification Commands

```bash
# Full zero-warning build (serialized, 1 thread)
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 lake build

# 3-stage static hygiene + .olean freshness + trustLevel=0 C++ kernel replay
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 ./scripts/verify_axioms.sh --verbose

# Opaque-box E2E suite (18 self-tests + 164 E2E checks)
PYTHONDONTWRITEBYTECODE=1 bash verify/run_e2e.sh --self-test
flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" PYTHONDONTWRITEBYTECODE=1 LEAN_NUM_THREADS=1 bash verify/run_e2e.sh --all --no-build

# Independent witness verifiers
python3 -B search/lower/verify_witness.py --witness search/lower/witnesses/frontier_c7_d220_partgadget.json --verify-lean ShannonC7/FrontierLower.lean
python3 -B search/lower/verify_m1_tandon.py
python3 -B search/lower/verify_parity_peak.py --self-test --bundle-cert external/c7_proof_bundle/certificates/frontier_theorems_A_B_cert.json --witness search/lower/witnesses/winner_c5_nonunif.json
```

See `RESULTS.md` and `notes/progress.md` for complete theorem tables, honest barriers, and dead ends.
