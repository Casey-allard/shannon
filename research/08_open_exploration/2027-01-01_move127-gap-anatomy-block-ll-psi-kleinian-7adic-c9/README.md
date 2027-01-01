# Move 127 — Gap Anatomy: Asymmetric Clique-Tube Cut vs. `B_3`, $\Psi_I$ Trough Trap, Kleinian / $7$-adic Frostman, & Fermat-Hyperplane $C_9$ vs. $C_7..C_{13}$

| Field | Value |
| :--- | :--- |
| Status | closed (succeeded by [`move128`](../2027-01-01_move128-asymmetric-convexity-reduction-and-2n-clique-ray-hierarchy/README.md)) |
| Started | 2027-01-01 |
| Question | What controls the 1.77% $\Theta(C_7)$ gap across non-product 2-block cuts and $\Psi_I$ flattening, Kleinian base-$\omega$ / $7$-adic Frostman ultrametric structure, and Galois-silent $C_9$ vs. Galois-obstructed $C_7..C_{13}$ gap scaling? |
| Builds on | [`move126`](../2027-01-01_move126-weighted-lovasz-curvature-legendre-hierarchy-and-signed-tiling/README.md) |
| Assumption it breaks | Drops Move 126's symmetry-only weight restriction ($w(-a)=w(a)$) via the asymmetric clique-tube plateau cut $e_{\{0,1\}}^{\otimes (n-1)}\otimes w^{(1/2)}$ (killing `B_3`!), tests genuinely untouched Kleinian $\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ & $7$-adic Frostman geometry, and compares Galois-silent $C_9$ Fermat hyperplanes against $C_7, C_{11}, C_{13}$ |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 127 results ([`REPORT_M127_GAP_ANATOMY_KLEINIAN_7ADIC_C9.md`](REPORT_M127_GAP_ANATOMY_KLEINIAN_7ADIC_C9.md)):**
  - **Theorem 127.1 (`proved (written)` + `computer-assisted (exact arithmetic)`):** The asymmetric clique-tube plateau cut $\mathbf{1}_{\{0,1\}^2}\otimes w^{(1/2)} = e_{\{0,1\}}^{\otimes 2}\otimes w^{(1/2)} \le 3$ **kills Move 126's flat survivor `B_3`** (`3.078707 > 3.000000`, **`+2.62%`**; real `I_33 = 2.696970`), exposing Move 126's symmetric-only weight blind spot; proves the exact greedy $\Psi_I$-trough trap locking onto $h^d$ (`10/10` cases across `C_5..C_{13}`); empirical `1/d` fit (`c = 0.319431`) predicts `d = 6` target `~1,210`.
  - **Theorem 127.2 (`proved (written)` + `computer-assisted (exact arithmetic)`):** Exact Kleinian $\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ period-3 base-$\omega$ residue law (`512/512` strings), min-norm spectrum `{0:0, ±1:1, ±3:2, ±2:4}`, non-linear rule audit (`kleinian_norm_ge_3`: `10/10, 30/33, 61/108`), real $C_7$ convergence to uniform norm `2.000/coord` (`I_367: 2.006`), and universal $7$-adic Frostman ball bounds (`0` violations across all perms tested, $\log_7(\text{Ocean}) + \dim_H(T_\infty) = 1.1717 > 1$).
  - **Theorem 127.3 (`proved (written)` + `computer-assisted (exact arithmetic)`):** Fermat-hyperplane vs. Mersenne-collision dichotomy (`C_5: 5, 0.00%`; **`C_9: 81, 0.76%`**, `off_line_max = 8.61e-15`, maximal & 1-swap-locked; **`C_{17}: 4,913, 0.65%`** vs. Mersenne `C_7, C_{15}, C_{31}`); `d=3` hyperplane counts `C_7: 0, C_9: 8, C_{11}: 24`; `C_{11}^3` verified `148`-IS (`1.80%`, `neg_frac = 0.0008` already at $d=3$ vs. `C_9`'s `0.0000`).
- **Next step (`Move 128`):** Run the **full Asymmetric Heterogeneous Legendre–Lovász Hierarchy $\mathrm{LL}_n^{\mathrm{asym}}(C_7)$** (dropping $w(-a)=w(a)$!) across `n = 2, 3, 4` to test whether asymmetric clique-tube + plateau cuts push $\mathrm{LL}_3(C_7) < \vartheta_7^3$ and $\mathrm{LL}_4(C_7) < \vartheta_7^4$ (and lift Move 117's $H_2^{\mathrm{LP}}$ above `0`).

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M127_GAP_ANATOMY_KLEINIAN_7ADIC_C9.md` | Proofs of Theorems 127.1–127.3, verified tables, and honest scope | yes |
| `checks/check_track1_block_ll_and_psi_flattening.py` | Track 1 standalone verifier (`PASS`, `-W error`, `27.63s`) | yes |
| `checks/check_track2_kleinian_and_7adic.py` | Track 2 standalone verifier (`PASS`, `-W error`, `0.18s`) | yes |
| `checks/check_track3_cross_cycle_gap_and_c9.py` | Track 3 standalone verifier (`PASS`, `-W error`, `0.05s`) | yes |
| `data/track1_block_ll_and_psi_flattening.json` | Track 1 curated JSON (`allow_nan=False`) | yes |
| `data/track2_kleinian_and_7adic.json` | Track 2 curated JSON (`allow_nan=False`) | yes |
| `data/track3_cross_cycle_gap_and_c9.json` | Track 3 curated JSON (`allow_nan=False`) | yes |

## Evidence

1. **Track 1 (`check_track1_block_ll_and_psi_flattening.py`, `PASS`, `27.63s`):** `calibration_suite = PASS`; `36` 2-block $\vartheta$ pairs + top-8 $\vartheta'$ pairs verified (`I_33` `0` viol.); `K4_00 x plat` kills `B_3` (`3.078707 > 3.000000`, `ratio = 1.026236`); greedy $\Psi_I$-trough locks onto $h^d$ in `10/10` cases; `1/d` fit `c = 0.319431`, `d=6` predicted `1,210.2`.
2. **Track 2 (`check_track2_kleinian_and_7adic.py`, `PASS`, `0.18s`):** Kleinian identities & period-3 law (`512/512` strings); min norms `{0:0, ±1:1, ±3:2, ±2:4}`; `kleinian_norm_ge_3` (`10, 30, 61`); real $C_7$ mean norm `3.333 -> 2.006`; $7$-adic Frostman ball violations `0` across all perms (`I_3..I_367` + `C_5` controls).
3. **Track 3 (`check_track3_cross_cycle_gap_and_c9.py`, `PASS`, `0.05s`):** Fermat hyperplanes `C_5(5, 0%)`, `C_9(81, 0.76%)`, `C_{17}(4913, 0.65%)`; Mersenne collisions `C_7, C_{15}, C_{31}`; `d=3` hyperplanes `C_7:0, C_9:8, C_{11}:24`; `C_9^3 H_3` dual-line err `8.61e-15`, maximal, `free_m0 = 1`, `swap_82 = False`; `C_{11}^3 = 148` (`1.80%`, `neg_frac = 0.0008`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M127.1` (`K4_00 x plat` kills `B_3`, greedy $h^d$ trap, `1/d` fit)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M127` §1 | `checks/check_track1_block_ll_and_psi_flattening.py` | `W32.3`, `G_27`, `C5_4_kf`, `I_33` `PASS` |
| **`M127.2` (Kleinian $\mathbb{Z}[\omega]$ & $7$-adic Frostman law)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M127` §2 | `checks/check_track2_kleinian_and_7adic.py` | `C5_2`, `C5_4_lin`, `C5_4_kf` `PASS` |
| **`M127.3` (Fermat vs. Mersenne & cross-cycle $\Psi_I$ scaling)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M127` §3 | `checks/check_track3_cross_cycle_gap_and_c9.py` | `C_5, C_7, C_9, C_{11}, C_{13}, C_{17}` `PASS` |

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move127-gap-anatomy-block-ll-psi-kleinian-7adic-c9/checks/check_track1_block_ll_and_psi_flattening.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move127-gap-anatomy-block-ll-psi-kleinian-7adic-c9/checks/check_track2_kleinian_and_7adic.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move127-gap-anatomy-block-ll-psi-kleinian-7adic-c9/checks/check_track3_cross_cycle_gap_and_c9.py
```

## Closing summary

Move 127 kills Move 126's flat survivor `B_3` (`+2.62%`) via an asymmetric clique-tube plateau cut, establishes the Kleinian $\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ and $7$-adic Frostman laws, proves the exact greedy $\Psi_I$-trough trap ($h^d$), and uncovers the Fermat-hyperplane vs. Mersenne-collision dichotomy separating Galois-silent $C_9$ (`0.76%`, `neg=0`) from $C_7$ and $C_{11}$ (`neg=0.0008` already at $d=3$).
