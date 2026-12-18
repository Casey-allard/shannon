# Cycle 27 Plan — Bounded 3-Cycle Option-1 Synthesis (Sprint 2 of 3: Cycles 26–28)

## Strategic Mandate
- **Option 1 Only:** Spend **ZERO** effort grinding minor finite-$n$ lower-bound bumps above `3.258839180620259`. Attack **ONLY** mechanisms capable of breaking `< 3.317667207395` or proving asymptotically `Theta(C_7) = 3.317667207395` (`7*cos(pi/7)/(1+cos(pi/7))`).
- **Certified Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`), plus `Thm B25.2` certifying `alpha_q(C_7^{boxtimes 2}) = alpha(C_7^{boxtimes 2}) = 10 < 11`.
- **Legacy & Prior Work:** Consult `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md` for read-only prior assets (`upper_attack_v6/gen1–gen24`, `discovery_v5_archive/`, `/mnt/nvme2tb/shannon_exact_attack/`, `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`, `ternary_mod256_engine.py`). **NEVER modify** `upper_attack_v6/`, `discovery_v5_archive/`, `/mnt/nvme2tb/shannon_exact_attack/`, `ShannonC7/`, `papers/paper/`, or `papers/arxiv_paper_c7_lower/`.

## Closed Branches (Gen 1–24 + Cycles 1–26)
- All Gen 1–24 & Cycles 1–25 seals (Haemers/catalytic-Haemers `Thm A23.1–A23.2`, finite degree-`2k` Kronecker SOS, non-PSD Motzkin–Straus/Horn, reverse-HC/Shearer/Rényi, weak-clique 3-tensors, single-type/quadratic `c_I(z)` LPs, unweighted supersaturation, `C_7^{boxtimes 2}` 1-copy `alpha_q = 10`).
- **Cycle 26 Seals:** `F179` single-orbit (`O(1/|I|) -> 0`), `F196`, finite-dim `F325/F262/F294/F299` via Haagerup (`Thm W32.4(a)`), raw finite-`n` `NPA-(1+AB)` (`G2/G3` failure on `C5 x C7` & `C7 x C7c`), `F157/F175/F176/F186`, raw & 2-copy `Las_3^+` / `phi_2` (0 dist-3 triangles), `G_3^{boxtimes m}` fixed-wt `Las_2^+`, `F159` Kelley–Meka (`C5^6_nonlin125` `G1` reversal), uncoupled `G78(c)` spatial triples, `F229` Bethe cavities (`7/4 = 1.75`), and `F234` Haar–Hoffman (`7.0`).

---

## Execution Hygiene & Gate Standards
- Standard runner command for ALL scripts:
  ```bash
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>
  ```
- Coder probes: `< 45s` standalone each. Inventor scripts: `< 60s` standalone each (`exit 0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `<= 3s` SAT/MILP caps).
- Mandatory Falsification Checks: `C5^{4,6}_{lin,nonlin}` stress tests, `gate_harness.py` (`G1–G4`), and `Rule #1` edge/shell checks as applicable.

---

## `@lab-coder` Two Shared Probes (`cycle27/coder/`)
1. `probe_privglue_exact_lp_and_verlinde.py`:
   - Extract concise OpenAI corpus digest for `F088, F091, F101, F113, F161, F182, F208, F265, F273, F276, F326, F329` from `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`.
   - Symmetry-reduced active-set `HiGHS` / Farkas screen on `priv_u1_u1` (`2,793,726` zeros) & `priv_u1_u2` (`2,764,338` zeros) using factored block scanning + active-set `<= 3000` rows (NEVER `2.79M x 1380` dense OOM!) + `ternary_mod256_engine.py`.
   - `Ver_5`, `Ver_7` fusion matrices and quantum-dimension eigendata.
2. `probe_blowup_npa_and_peps_mahler.py`:
   - Wreath-reduced `NPA-(1+AB)` on `C_7^{boxtimes 2}[overline{K_k}]` for `k = 1, 2, 3, 4` using constant `block_dims=[8,5,5,3,10,1^7]` symmetry.
   - Mahler/isotropic baselines of `TH(G)`, `TH(overline{G})`, and `STAB(G)`.
   - `F113` independence-polynomial root loci & `F265` 2D strip/plaquette boundary eigenvalues calibrated on `C5`.

---

## Four Inventor Targets (`cycle27/{algebra,banach,packing,sift}/`)

### Target A (`@inventor-algebra`) — `cycle27/algebra/`
- **`M27-A1` (`H_{15,4}^{priv_glue}` Exact Farkas / Cutting-Plane LP):** Exact Farkas / active-set cutting-plane `HiGHS` LP resolution of `H_{15,4}^{priv_glue}` (`priv_u1_u1` `2,793,726` zeros & `priv_u1_u2` `2,764,338` zeros under exact `A<->B`, `±1`, `H82`-stabilizer orbits — **MUST** use factored block scanning + active-set `<= 3000` rows, NEVER `2.79M x 1380` dense OOM!) deciding `w_0^{(4)} = 15` (`R_sat^* = 1/4`), plus `ternary_mod256_engine.py`.
- **`M27-A2` (OpenAI `F208` Verlinde Tensor Fusion Rank):** Mine `F208` (`Ver_5`, `Ver_7` symmetric tensor fusion rings with non-integer quantum dimensions `phi`, `2*cos(pi/7)` escaping `Thm A23.1`), testing `Ver_p`-categorical rank against `G1–G4` and `gate_harness.py`.

### Target B (`@inventor-banach`) — `cycle27/banach/`
- **`M27-B1` (OpenAI `F088, F091, F101, F329` Convex Geometry & Metric Entropy):** Mine `F088, F091, F101, F329` (Mahler polar volume, `L_p`/log-Brunn–Minkowski mixed volumes, isotropic constants, & metric-entropy duality failure) on `TH(G)`, `TH(overline{G})`, `STAB(G)` across `C5..K(7,3)` + `gate_harness.py`.
- **`M27-B2` (`C_7^{boxtimes 2}` Wreath-Reduced `NPA-(1+AB)` Blowup Limit):** Compute `alpha_q^*(C_7^{boxtimes 2}) = lim_{k->infty} (1/k) * alpha_q^{(1+AB)}(C_7^{boxtimes 2}[overline{K_k}])` for **`k = 1, 2, 3, 4`** using constant `block_dims=[8,5,5,3,10,1^7]` symmetry.

### Target C (`@inventor-packing`) — `cycle27/packing/`
- **`M27-P1` (OpenAI `F113` Root Loci):** Mine `F113` (matching / log-concave independence-polynomial root loci on `C5..K(7,3)`).
- **`M27-P2` (OpenAI `F265` Exact 2D Plaquette PEPS):** Mine `F265` (exact 2D plaquette PEPS / `C_7^{boxtimes 2} x P_infty` & `C_7^{boxtimes 3} x P_infty` boundary-MPS transfer-operator free entropy, calibrated on `C5 = sqrt(5)`).

### Target D (`@inventor-sift`) — `cycle27/sift/`
- **`M27-S1` (OpenAI `F161` & `F182` Fourier/Motif Probes):** Mine `F161` (Sidorenko/forcing motif homomorphism densities) & `F182` (intersective polynomial-difference Fourier energy) across `C7..C7_p6(1109)` vs `C5^{2,4,6}_{lin,nonlin}`.
- **`M27-S2` (Coupled Multi-Orbit + PSD 3-Point Plaquette Cone):** Couple **2-orbit multi-frequency quadratic cyclotomic constraints** AND **PSD 3-point Fourier plaquette Gram matrices** (embedding `G78(c)`'s `-0.0944127` inside a PSD 3-point cone) on `C5, C5_sq, C7, C7_sq, C7_compl` (`G1–G4`, `Rule #1`).

---

## Critique & Acceptance (`@gate-critic`) — `cycle27/critic/cycle27_scoreboard.md`
- Independently verify both coder probes and all 4 inventor deliverables under `prlimit --as=2147483648 ... -B -u -W error`.
- Enforce strict `C5^{4,6}_{lin,nonlin}` & `Rule #1` falsification and record full verdict (`APPROVED` / `REJECTED` + exact theorems/runtimes/pass status) in `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/critic/cycle27_scoreboard.md`, then tag `@coordinator`.
