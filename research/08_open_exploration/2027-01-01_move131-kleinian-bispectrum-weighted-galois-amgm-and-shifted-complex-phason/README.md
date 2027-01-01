# Move 131 — Kleinian Integer Bispectrum, Exact Galois Geometric-Mean Cone inside `CLQ_n(C_7)`, & Shifted Multi-Multiplier 2D Complex Phason Tori

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2027-01-01 |
| Question | Can the exact Kleinian integer bispectrum B_QR(k) in Z[(1+i*sqrt(7))/2], the exact convex Galois geometric-mean cone inside CLQ_n(C_7), and shifted multi-multiplier 2D complex phason tori Z[i]/(alpha) and Z[omega]/(alpha) break the n=4 upper collapse or improve d=4,6 packings? |
| Builds on | [`move130`](../2027-01-01_move130-complex-bispectrum-phason-resonances-and-galois-3class-quantization/README.md), [`gen14_proposal.md`](../../../04_specialized_attacks/upper_attack_v6/gen14/wild/gen14_proposal.md) (`Thm W22.2'/W22.3'`), [`DIVISIBLE_PACKETS.md`](../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/DIVISIBLE_PACKETS.md) |
| Assumption it breaks | Replaces intensity-only / inversion-symmetric SDP relaxations with exact $\mathbb{Z}[\omega]$ QR-bispectrum integrality + exact convex Galois-GM cuts (`n=4`), and upgrades unshifted 1-multiplier 2D phason rounding to shifted multi-multiplier tori with exact/polish MIS |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 131 results ([`REPORT_M131_KLEINIAN_BISPECTRUM_GALOIS_GM_AND_SHIFTED_PHASON.md`](REPORT_M131_KLEINIAN_BISPECTRUM_GALOIS_GM_AND_SHIFTED_PHASON.md)):**
  - **Theorem 131.1 (Kleinian Integer Bispectrum & Chiral Asymmetry, `26.10s PASS`):** $\mathcal{B}_{\mathrm{QR}}(k) := F(k)F(2k)F(4k) \in \mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ is exact across all `6` benchmark $C_7$ codes (`I_3..d6_M1120`, `0` parity violations, translation invariance `<= 1.7e-17`), with Kleinian chirality climbing **`0.0%` (`I_3`) → `62.5%` (`I_10`) → `96.5%` (`I_33`) → `94.8%` (`I_108`) → `98.6%` (`I_367`) → `99.9%` (`d6_M1120`)** vs `0.0%` on inversion-symmetric controls `C7_sym_I3^{1..3}`.
  - **Theorem 131.2 (Exact Galois-GM Cone inside `CLQ_n(C_7)` & Hölder Decay Law):** Exact AM–GM cutting-plane LP (`HiGHS`, zero warnings under `-W error`) yields `n=2: 10.35514447` (`-0.144856` vs `10.5`), `n=3: 36.23349921` (`-0.098041` vs `36.33154047`), and **`n=4: 121.14453886` (`-0.007654` strictly below $\vartheta_7^4 = 121.15219321$!)** — first convex relaxation at `n = 4` to break the M128/M129 collapse. Real codes pass (`min M*gm = 1.0, 1.0, 3.144, 1.455`); `C_5` calibration confirms `5 | M` allows `20` zero norms while `M = 4` restores `min N = 1`. Exact Hölder decay rate $\rho_{\mathrm{GM}} = 0.066534$ matches `Del+GM_FP` (`gap(4)/gap(3) = 0.066047`), isolating the `N_crit^{1/3} = 6.090258` per-coordinate barrier (vs `d6_M1120` `2.5868` / `n_2=0: 2.2818`).
  - **Theorem 131.3 (Shifted Multi-Multiplier 2D Complex Phason Tori, `38.90s PASS`):** Polak–Schrijver `d=5, M=382` calibrates (`zero=355`, `uni=361`). On `d=4` (exact MIS + aug): `Z[i]` (`11+2i, M=125`) hits **`102`** (`+1` vs M130), `Z[omega]` (`-7+8w, M=121`) lifts `93->97` (`+aug 99`). On `d=6` (polish + aug): `Z[i]` (`31+10i, M=1061, pow`) drops edges `155->100`, lifts MIS `926->973`, **`+aug = 993`** (`+190` over M130's `803`, `+560` over 1D `433`, still `< 1,120`); `Z[omega]` hits `911`, `Z[omega]_eucl` `787`.
- **Next step:** Attack the **chiral Kleinian imaginary coordinate $b_k \in \mathbb{Z}$** (`94.8%–99.9%` nonzero!) directly with non-inversion-symmetric constraints / phase-coupled bounds beyond `N(k) >= 1`, rather than symmetry-quotients with global inversion or unshifted/plain 2D torus rounding.

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M131_KLEINIAN_BISPECTRUM_GALOIS_GM_AND_SHIFTED_PHASON.md` | Full proofs of Thms 131.1–131.3, tables, prior-art credits, and honest scope | yes |
| `checks/check_track1_kleinian_bispectrum_and_galois_gm.py` | Track 1 standalone verifier (`PASS`, `-W error`, `26.10s`) | yes |
| `checks/check_track2_shifted_complex_phason_and_mis.py` | Track 2 standalone verifier (`PASS`, `-W error`, `38.90s`) | yes |
| `data/track1_results.json` | Track 1 curated JSON (`allow_nan=False`) | yes |
| `data/track2_results.json` | Track 2 curated JSON (`allow_nan=False`) | yes |

## Evidence

1. **Track 1 (`check_track1_kleinian_bispectrum_and_galois_gm.py`, `PASS`, `26.10s`):** Exact $\mathcal{B}_{\mathrm{QR}}(k) \in \mathbb{Z}[\omega]$ verified on all `6` codes (`I_3..d6_M1120`, `0` parity viol., translation inv. `<= 1.7e-17`); chirality `0% -> 99.9%` vs `0%` on `C7_sym_I3^{1..3}`; `CLQ_n + Galois-GM` achieves `10.35514447` (`n=2`), `36.23349921` (`n=3`), `121.14453886` (`n=4 < vt_7^4`); `Del+GM_FP` matches Hölder $\rho_{\mathrm{GM}} = 0.066534$ (`gap(4)/gap(3)=0.066047`); `C_5` & real-code soundness `PASS`.
2. **Track 2 (`check_track2_shifted_complex_phason_and_mis.py`, `PASS`, `38.90s`):** `d=5, M=382` calibrated (`355/361`); `d=4` exact MIS + aug reaches `102` (`Z[i]`), `99` (`Z[omega]`), `96` (`Z[omega]_eucl`); `d=6` shift opt + greedy+1-to-2 polish + aug reaches **`993`** (`Z[i]`, `M=1061`, `155->100` edges), `911` (`Z[omega]`), `787` (`Z[omega]_eucl`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M131.1` (Kleinian integer bispectrum & chiral asymmetry)** | `proved (written)` + `computer-assisted` | `REPORT_M131` §1 | `checks/check_track1_kleinian_bispectrum_and_galois_gm.py` | `I_3..d6_M1120` + `C7_sym_I3^{1..3}` `PASS` |
| **`M131.2` (Exact Galois-GM cone inside `CLQ_n(C_7)` & Hölder decay)** | `proved (written)` + `computer-assisted` | `REPORT_M131` §2 | `checks/check_track1_kleinian_bispectrum_and_galois_gm.py` | `C_5`, `I_3..I_108`, `n=2,3,4` `PASS` |
| **`M131.3` (Shifted multi-multiplier 2D complex phason tori)** | `computer-assisted (exact arithmetic)` | `REPORT_M131` §3 | `checks/check_track2_shifted_complex_phason_and_mis.py` | `PS d=5`, `d=4` exact MIS, `d=6` pairwise `PASS` |

## Reproduction

```sh
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move131-kleinian-bispectrum-weighted-galois-amgm-and-shifted-complex-phason/checks/check_track1_kleinian_bispectrum_and_galois_gm.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move131-kleinian-bispectrum-weighted-galois-amgm-and-shifted-complex-phason/checks/check_track2_shifted_complex_phason_and_mis.py
```

## Closing summary

Move 131 proves that every $C_7$ code has an exact translation-invariant Kleinian integer bispectrum $\mathcal{B}_{\mathrm{QR}}(k) \in \mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ that becomes `99.9%` chiral by `d = 6` (`0%` under inversion symmetry), delivers the first convex relaxation at `n = 4` strictly below $\vartheta_7^4$ (`CLQ_4 + Galois-GM = 121.14453886`, while pinpointing its exact $\rho_{\mathrm{GM}} = 0.066534^n$ Hölder decay & `6.090258` barrier), and lifts shifted 2D Gaussian phason tori to `102` (`d = 4`) and `993` (`d = 6`, `+190` over M130, still `< 1,120`).
