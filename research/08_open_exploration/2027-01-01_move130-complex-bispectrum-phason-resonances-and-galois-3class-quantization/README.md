# Move 130 — Complex Phase Closure (Sayre Bispectrum), Complex Phason Resonances, & Cyclotomic $\mathbb{Z}[\zeta_7]$ Galois 3-Class Quantization

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2027-01-01 |
| Question | Can complex phase closure (Sayre bispectrum), 2D complex phason resonances (Z[i] / Z[omega]), or cyclotomic Z[zeta_7] Galois 3-class quantization break the Lovasz theta barrier or beat d=4/d=6 packings? |
| Builds on | [`move129`](../2027-01-01_move129-entangled-2block-collapse-psi-integrality-and-d6-unfreezing/README.md), Stage 28 chiral bispectrum, Move 100 [`HIDDEN_OCTAVE.md`](../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/HIDDEN_OCTAVE.md) |
| Assumption it breaks | Drops the real-valued intensity-only blind spot (`|F(k)|^2`) of all SDP/Lovász hierarchies — directly attacking invisible complex phases $\theta(k)$, 2D complex phason tori $\mathbb{Z}[i]/(\alpha)$ & $\mathbb{Z}[\omega]/(\alpha)$, and exact $\mathbb{Z}[\zeta_7]$ Galois conjugacy |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 130 results ([`REPORT_M130_COMPLEX_PHASE_PHASON_AND_GALOIS_QUANTIZATION.md`](REPORT_M130_COMPLEX_PHASE_PHASON_AND_GALOIS_QUANTIZATION.md)):**
  - **Theorem 130.1 (Sayre Bispectrum & Phase Retrieval, `5.79s PASS`):** Exact cubic bispectrum conservation verified (`< 1e-10`) across `10` codes; `C_5` controls have `0.0000` leakage vs `C_7` (`e_FA` bounces UP at `d = 4`: `0.0602 -> 0.0693 -> 0.0599 -> 0.0453`!). Persistent sign-lock on `(1,1,-2)` (`< 0`), `(1,2,-3)` (`< 0`, strictly rational $\mathrm{Re}\,\mathcal{B}$!), `(2,2,-4)` (`> 0`), `(3,3,-6)` (`> 0`). Holographic RAAR/GS phase retrieval recovers `C5_2, C9_H3, C7_I10` exactly (`<= 4.4e-16`), while `B_4^{all}` leaves `Sayre = 0.6876` (`pruned_IS = 43`).
  - **Theorem 130.2 (Phason Resonances & 2D Complex Tori, `6.21s PASS`):** `7^5 == -1 (mod 382)` (`k_min = 108`, `M/k = 3.537037`; sign corrected vs. probe label) is **completely isolated across `d = 4..10`** (`0` hits in `d = 4, 7, 8, 9, 10`; weak `M = 905` in `d = 6`). Paired 2D $(\mathrm{Re}, \mathrm{Im})$ complex phason tori $\mathbb{Z}[i]/(\alpha)$ crush 1D real projections: **`101` vs `89`** at `d = 4` (`11+i, γ=3+4i`) and **`803` vs `433`** at `d = 6` (`27+20i, γ=1+3i`).
  - **Theorem 130.3 (Galois 3-Class Support & $\mathbb{Z}[\zeta_7]$ Norms, `0.21s PASS`):** Enforcing exact Galois 3-class support on $F_A = 0$ is **`INFEASIBLE` on $C_7^{\boxtimes 1..6}$** (vs `C_5`: `n=1,3` `INFEAS`, `n=2,4` `FEAS = 5, 25`!), though `E_miss / vt_7^n = O(1)` (share decays `~ 7^{-n}` — finite-$n$ obstruction, not yet a rate gap). All real codes `I_3..I_367` have `0` zero norms (`min = 1`, exact integers `<= 3.2e-14`), `d6_M1120` has `0 / 19,608` zero norms (`min = 7`), while **`B_4^{all}` violates Galois conjugacy on `6 / 7` (`85.7%`)** of its nonzero symmetric triples!
- **Next step (`Move 131`):** (1) Test the exact **Galois-orbit AM–GM floor** (`|F(k)|^2 + |F(2k)|^2 + |F(3k)|^2 >= 3` for $7 \nmid M$) inside `CLQ_n(C_7)` + rational $\mathrm{Re}\,\mathcal{B}(1,2,-3)$ constraints on $C_7^{\boxtimes 4}$; (2) add **phase-shift optimization $\sigma \in [0, M)^d$** (turning `354 -> 367` on `M = 382`) to paired 2D $\mathbb{Z}[i]/(\alpha)$ and $\mathbb{Z}[\omega]/(\alpha)$ phason tori on `d = 4` and `d = 6`.

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M130_COMPLEX_PHASE_PHASON_AND_GALOIS_QUANTIZATION.md` | Full proofs of Thms 130.1–130.3, tables, and honest scope | yes |
| `checks/check_track1_complex_bispectrum_and_phase_retrieval.py` | Track 1 standalone verifier (`PASS`, `-W error`, `5.79s`) | yes |
| `checks/check_track2_complex_phason_resonances.py` | Track 2 standalone verifier (`PASS`, `-W error`, `6.21s`) | yes |
| `checks/check_track3_galois_3class_and_cyclotomic_norm.py` | Track 3 standalone verifier (`PASS`, `-W error`, `0.21s`) | yes |
| `data/track1_complex_bispectrum_and_phase_retrieval.json` | Track 1 curated JSON (`allow_nan=False`) | yes |
| `data/track2_complex_phason_resonances.json` | Track 2 curated JSON (`allow_nan=False`) | yes |
| `data/track3_galois_3class_and_cyclotomic_norm.json` | Track 3 curated JSON (`allow_nan=False`) | yes |

## Evidence

1. **Track 1 (`check_track1_complex_bispectrum_and_phase_retrieval.py`, `PASS`, `5.79s`):** Sayre & cubic conservation `< 1e-10` on all `10` codes; `d = 4` `e_FA` jamming bump (`0.0693`); universal sign-lock on `(1,1,-2)`, `(1,2,-3)` (rational $\mathrm{Re}\,\mathcal{B}$), `(2,2,-4)`, `(3,3,-6)`; RAAR/GS recovers `C5_2, C9_H3, C7_I10` (`<= 4.4e-16`), `B_4^{all}` `Sayre = 0.6876`.
2. **Track 2 (`check_track2_complex_phason_resonances.py`, `PASS`, `6.21s`):** Exact `7^5 == -1 (mod 382)` (`k_min = 108`) isolated across `d = 4..10`; paired 2D $\mathbb{Z}[i]/(\alpha)$ yields `101` (`d=4`) and `803` (`d=6`), verified pairwise conflict-free.
3. **Track 3 (`check_track3_galois_3class_and_cyclotomic_norm.py`, `PASS`, `0.21s`):** `C_7^{1..6}` `INFEAS` vs `C_5` even/odd parity (`1,3` `INFEAS`, `2,4` `FEAS = 5, 25`); `I_3..I_367` `0` zeros (`min=1`), `d6_M1120` `0 / 19,608` zeros (`min=7`); `B_4^{all}` violates Galois conjugacy on `6 / 7` (`85.7%`) nonzero triples.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M130.1` (Sayre cubic law, sign-lock, & phase retrieval)** | `proved (written)` + `computer-assisted` | `REPORT_M130` §1 | `checks/check_track1_complex_bispectrum_and_phase_retrieval.py` | `C5_2, C5_4_kf, C9_H3, I_3..d6_M1120` `PASS` |
| **`M130.2` (`7^5 == -1 mod 382` isolation & 2D complex phason tori)** | `computer-assisted (exact arithmetic)` | `REPORT_M130` §2 | `checks/check_track2_complex_phason_resonances.py` | `d=4..10` exact + pruned IS verified |
| **`M130.3` (Galois 3-class infeasibility & $\mathbb{Z}[\zeta_7]$ norms)** | `proved (written)` + `computer-assisted` | `REPORT_M130` §3 | `checks/check_track3_galois_3class_and_cyclotomic_norm.py` | `C_5^{1..4}, C_7^{1..6}, I_3..d6_M1120` `PASS` |

## Reproduction

```sh
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move130-complex-bispectrum-phason-resonances-and-galois-3class-quantization/checks/check_track1_complex_bispectrum_and_phase_retrieval.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move130-complex-bispectrum-phason-resonances-and-galois-3class-quantization/checks/check_track2_complex_phason_resonances.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move130-complex-bispectrum-phason-resonances-and-galois-3class-quantization/checks/check_track3_galois_3class_and_cyclotomic_norm.py
```

## Closing summary

Move 130 uncovers three crisp complex-information signatures completely invisible to Lovász SDPs: (1) persistent $C_7$ bispectrum sign-lock + `B_4^{all}` `0.688` holographic phase-retrieval residual (`C7_I10` exact `4.4e-16`), (2) complete isolation of $7^5 \equiv -1 \pmod{382}$ across $d = 4..10$ alongside paired 2D $\mathbb{Z}[i]/(\alpha)$ phason tori crushing 1D projections (`101` vs `89`, `803` vs `433`), and (3) exact Galois 3-class infeasibility on $C_7^{\boxtimes 1..6}$ (`B_4^{all}` violates `6/7 = 85.7%` of nonzero triples; `d6_M1120` has `0/19,608` zero norms, `min = 7`).
