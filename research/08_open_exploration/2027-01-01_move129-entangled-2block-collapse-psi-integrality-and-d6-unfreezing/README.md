# Move 129 — Entangled 2-Block Collapse, Exact $\{0,1\}$ $\Psi_I$-Splitting Law, & `d = 6` Unfreezing / LNS Audit

| Field | Value |
| :--- | :--- |
| Status | closed (succeeded by [`move130`](../2027-01-01_move130-complex-bispectrum-phason-resonances-and-galois-3class-quantization/README.md)) |
| Started | 2027-01-01 |
| Question | Do entangled multi-block weighted-Lovasz cuts or {0,1} Psi_I splitting separate Theta(C_7) from vt(C_7), and can unfreezing d6_M1120 / balanced 6D LNS push alpha(C_7^6) past 1,120 toward 1,210? |
| Builds on | [`move128`](../2027-01-01_move128-asymmetric-convexity-reduction-and-2n-clique-ray-hierarchy/README.md), [`move116`](../2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/README.md), [`move117`](../2027-01-01_move117-opusa-685-k3excl-sep16/README.md) |
| Assumption it breaks | Drops Move 128's 1-coordinate product cut restriction (testing full entangled 2-block $\mathrm{TH}(\overline{C_7^{\boxtimes 2}})^{\mathrm{sym}}$ separation & $41\times 41$ lifted SDP + Delsarte PSD), tests exact 3-way $\{0,1\}$-splitting variance anatomy on $\Psi_I$, and attempts high-acceptance cavity SA melting of `d6_M1120` |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 129 results ([`REPORT_M129_ENTANGLED_COLLAPSE_PSI_SPLIT_AND_D6.md`](REPORT_M129_ENTANGLED_COLLAPSE_PSI_SPLIT_AND_D6.md)):**
  - **Theorem 129.1 (`proved (written)` + `computer-assisted`):** Subadditivity sandwich $\vartheta_p^n - 2^n + 1 \le 1 + \vartheta(C_p^{\boxtimes n} \setminus N[0]) \le \vartheta_p^n$ forces asymptotic limit $\vartheta_p$ for all $n$-block non-product shift-max cuts (`C_7^2`: `10.747682`, `vt'=10.633271`). Adding Delsarte PSD on $C_7^{\boxtimes 2}$ gives **`TH(C_7^2)+PSD = 10.50000008`** and **`TH'(C_7^2)+PSD = 10.50000015`** (zero tightening beyond `CLQ_2 = 10.5`). On $C_7^{\boxtimes 4}$, entangled 2-block separation over $\mathrm{TH}(\overline{C_7^{\boxtimes 2}})^{\mathrm{sym}} \times \mathrm{TH}(\overline{C_7^{\boxtimes 2}})^{\mathrm{sym}}$ **collapses to `vt_7^4 = 121.15219321` in `2` rounds (`1` added cut)**, verified across `14` seeds (`max_viol = 1.0000000063`; `I_108`: `0.723522`).
  - **Theorem 129.2 (`proved (written)` + `computer-assisted`):** Exact 3-way $\{0,1\}$-splitting variance identity verified to `<= 6.94e-17` across all `10` codes (`C5_2..C9_H3`, incl. `d6_M1120`): real $C_7$ codes show monotonically climbing codeword excess $E_I$ (`1.1467 -> 1.8035`), $\min_{I}\Psi/\mu > 1.04$ for $d \ge 4$, and **`96.39%` of `d6_M1120`'s gap variance resides on $I^c$** (`Within I = 0.36%`), contrasting sharply with continuous `B_4^{ent}` (`E_I = 1.000000`).
  - **Track 2 (`d = 6` C99 `uint8_t` LNS/SA, `32.95s PASS`):** `33,920` cavity iterations (`13,184` melting `d6_M1120` with `87.1%` accept rate + balanced `I_33xI_33`, `I_108xI_10`, `RANDOM 817->925`) leave `best_M = 1,120` (`beat_1120 = False`). Diagnostics expose `d6_M1120` as a polarized rigid basin (`ax0_span = 129`, `E_I = 1.8035`, `2.65×` more negative pockets than `I_367 × I_3`).
- **Next step (`Move 130`):** Upper (`S1`) must move beyond linear weighted-Lovász SDP cuts to **nonlinear $\{0,1\}$ codeword-excess / $I^c$-variance constraints**; lower (`S4`) must target **global balanced 6D algebraic / cut-and-project constructions** rather than local cavity perturbation of `d6_M1120`.

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M129_ENTANGLED_COLLAPSE_PSI_SPLIT_AND_D6.md` | Full proofs of Thms 129.1–129.2, entangled collapse table, and `d = 6` LNS audit | yes |
| `checks/check_track1_entangled_collapse_and_psi_integrality.py` | Track 1 standalone verifier (`PASS`, `-W error`, `67.29s`) | yes |
| `checks/d6_unfreeze_lns.c` | Single-threaded C99 `uint8_t` conflict-counter LNS/SA solver | yes |
| `checks/check_track2_d6_unfreezing_and_psi_lns.py` | Track 2 compiler + runner + pure-Python verifier (`PASS`, `-W error`, `32.95s`) | yes |
| `data/track1_entangled_collapse_and_psi_integrality.json` | Track 1 curated JSON (`allow_nan=False`) | yes |
| `data/track2_d6_unfreezing_and_psi_lns.json` | Track 2 curated JSON (`allow_nan=False`) | yes |

## Evidence

1. **Track 1 (`check_track1_entangled_collapse_and_psi_integrality.py`, `PASS`, `67.29s`):** All `CLARABEL` solves strictly `OPTIMAL`; `1+vt(C_5^2\N[0])=5.0`, `C_7^2=10.747682` (`vt'=10.633271`), `C_9^2=18.646444`; `TH(C_7^2)+PSD=10.50000008`, `TH'(C_7^2)+PSD=10.50000015`; `C_7^4` entangled 2-block `LP=121.15219321 == vt_7^4` (`2` rounds, `1` cut, `verify_14=1.0000000063`, `I_108=0.723522`); 3-way $\{0,1\}$ variance split err `<= 6.94e-17` across all `10` codes (`d6_M1120`: `betw=3.26%`, `wI=0.36%`, `wIc=96.39%`, `E_I=1.8035`).
2. **Track 2 (`check_track2_d6_unfreezing_and_psi_lns.py`, `PASS`, `32.95s`):** `clang -O3 -Wall -Wextra -std=c99` clean compile, binary deleted from `scratch/` in `try...finally`; `33,920` LNS/SA iterations (`best_M=1120`, `beat_1120=False`), pure-Python pairwise conflict checks `PASS` on all returned witnesses and baselines (`I_33xI_33=1089`, `I_108xI_10=1080`, `I_367xI_3=1101`, `d6_M1120=1120`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M129.1` (All-block ceiling & `C_7^2`/`C_7^4` entangled 2-block collapse)** | `proved (written)` + `computer-assisted` | `REPORT_M129` §1 | `checks/check_track1_entangled_collapse_and_psi_integrality.py` | `C_5^2, C_7^2, C_7^4, C_9^2, I_108` `PASS` |
| **`M129.2` (Exact 3-way $\{0,1\}$ $\Psi_I$-splitting variance law)** | `proved (written)` + `computer-assisted` | `REPORT_M129` §2 | `checks/check_track1_entangled_collapse_and_psi_integrality.py` | `C5_2, C5_4_lin, C5_4_kf, I_3..d6_M1120, C9_H3` `PASS` |
| **`M129.3` (`d = 6` C99 LNS/SA melt & balanced audit)** | `computer-assisted (exact arithmetic)` | `REPORT_M129` §3 | `checks/check_track2_d6_unfreezing_and_psi_lns.py` | `I_33xI_33, I_108xI_10, I_367xI_3, d6_M1120` `PASS` |

## Reproduction

```sh
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move129-entangled-2block-collapse-psi-integrality-and-d6-unfreezing/checks/check_track1_entangled_collapse_and_psi_integrality.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move129-entangled-2block-collapse-psi-integrality-and-d6-unfreezing/checks/check_track2_d6_unfreezing_and_psi_lns.py
```

## Closing summary

Move 129 closes entangled 2-block weighted-Lovász hierarchies at $n = 4$ (`121.15219321 == vt_7^4`) and proves non-product 2-block cuts add zero tightening beyond `CLQ_2(C_7) = 10.5`, establishes the exact 3-way $\{0,1\}$ $\Psi_I$-splitting law (`96.39%` variance on $I^c$, climbing $E_I = 1.147 \to 1.804$), and shows via `33,920` C99 cavity iterations that `d6_M1120` is a rigid axis-0-polarized local basin (`span = 129`, `E_I = 1.8035`) rather than a smooth 6D quasicrystal.
