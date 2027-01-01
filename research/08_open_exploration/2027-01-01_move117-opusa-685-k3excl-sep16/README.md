# Move 117 — `[6,85]` Joint SDP on $C_5^4 \boxtimes G_{27}$, Full Delsarte `(C6)` Closure, & Multi-Gate `SEP16`/`ACT16` Renewal

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Fast Move 117: close unique `[6,85]` on $C_5^{\boxtimes 4} \boxtimes G_{27}$ via Fourier–Lovász excess integrality, inject physical $k_j=\pm 3$ edge exclusion beyond `(C1)-(C5)`, and build multi-gate non-`baseR5` `SEP16` renewal from `d6_M1120` |
| Builds on | [`move116`](../2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/README.md), [`calibration_suite.py`](../../../scripts/calibration_suite.py) |
| Assumption it breaks | (1) **Track 1 (`S3` Upper):** Upgrades Move 116's scalar `vartheta=25` single-shot `W(E_6)` bound to the joint `(D_5 wr S_4) x W(E_6)` Schrijver+eq product SDP (`X >= 0` + exact global pair sums) and exact `3*IS_25` excess exclusion. (2) **Track 2 (`S1 <-> S6` Upper):** Injects full physical-space edge exclusion `(C6)` ($A(z)=0$ on all $3^n-1$ edges + $A\ge 0$) beyond `(C1)-(C5)`. (3) **Track 3 (`S4` Lower):** Breaks Move 116's single-gate `baseR5` hypothesis (`B+O <= alpha, N+A+D <= alpha`) via `d6_M1120`'s full 16-mask `SEP16`/`ACT16` graphs (`N+A+O = 503`). |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`).
- **Execution:** Fast mode (`3` lean parallel workers, zero-matmul combinatorial kernels, `0%` `wick` CPU protecting `r4`) + independent adversarial audit (`PASS` after 3 minor Track 3 proof-statement fixes).
- **Next exact targets:** (1) Exact integer-certify the `<= 3x3` dual blocks of the `(D_5 wr S_4) x W(E_6)` SDP and inject `Lasserre-2` / `I_6` double-six cuts to close the remaining **`0.0554`** (`IS_6`: `0.00095`) on `[6,85]`; (2) move beyond *every* linear-in-$p(k)$ constraint (now sealed by `M117.T2.2–T2.3`) into **nonlinear $\{0,1\}$-integrality** ($\hat{f}*\hat{f} = \frac{|I_n|}{7^n}\hat{f}$ / $A(z)\in\frac{1}{|I_n|}\mathbb{Z}_{\ge 0}$) coupling $w_3=0$ and $w_3>0$ phases; (3) move past rigid `d6_M1120` (`0` swaps) and 1-/2-gate `m=2` ceilings to higher-arity / `d=7` multi-gate non-`baseR5` substitution structures.

### Independent question

Building on Move 117's verified results (`[6,85]` pushed down `3.01x` to `85.0554` / `IS_6: 85.00095`, full Delsarte `(C6)` sealed at `gap = 0.000000` with explicit all-$n$ 2-comp mixture $H_2^{\mathrm{fiber}} = 0.313/n \to 0$, and 1-/2-gate `m=2` `SEP16`/`ACT16` bounded $\le \alpha_G$ even for `N+A+O = 503`): (1) can `Lasserre-2` or `I_6` double-six cuts on the joint `(D_5 wr S_4) x W(E_6)` SDP close the remaining `0.0554` gap on `[6,85,0,0,0,0,0]`; (2) can nonlinear $\{0,1\}$-integrality ($\hat{f}*\hat{f} = \frac{|I_n|}{7^n}\hat{f}$) coupling $w_3=0$ and $w_3>0$ phases break the `M117.T2.3` product mixture; and (3) can a non-rigid multi-gate `d >= 7` / `k >= 3`-gate renewal graph escape the 1-/2-gate `m=2` ceiling toward Ocean (`3.258858884021`)?

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | Move 117 status, Current decision, Evidence, Claims, Reproduction | yes |
| `phase1_moves/TRACK1_OPUSA_685_INTEGRALITY.md` | Track 1 (`S3`): joint `(D_5 wr S_4) x W(E_6)` SDP `85.0554`, `3*IS_25` theorem, `alpha_2=6` | yes |
| `phase1_moves/TRACK2_K3_EXCLUSION_H2FIBER.md` | Track 2 (`S1 <-> S6`): `(C6)` LP `gap=0`, all-$n$ `p_mix` `0.313/n`, Krawtchouk DP | yes |
| `phase1_moves/TRACK3_SEP16_MULTIGATE_RENEWAL.md` | Track 3 (`S4`): `ACT16` `364`-clique, `363.4123` `m=2`, 1-/2-gate ceilings, `d6_M1120` rigidity | yes |
| `checks/check_track*.py` | Standalone single-threaded zero-matmul verifiers (`PASS`) | yes |
| `data/track*.json` | Curated certificates (`allow_nan=False`) | yes |
| `runs/SUMMARY.md` | Consolidated verification summary | yes |

## Evidence

1. **M117.T1 — `S3` Upper (`check_track1_opusa_685.py`, `PASS`):** New `174`-var `(D_5 wr S_4) x W(E_6)` Schrijver+eq product SDP shrinks `[6,85]` `3.0063x` from `85+1/6` to `85.05542247` (`CLARABEL`; `SCS: 85.05543498`; `IS_6: 85.000954`; transition at $n_1=25$). Exact `3*IS_25` remainder excess theorem yields `13022/33075 = 0.393711 > 524/11025` (`8.2837x`, killing all `14` sampled `M116` profiles with $n_2\ge 75$). Exact proof `alpha_2(C_5 x G_{27}) = 6`, `216v` spectrum, and zero-matmul `216`-bit SA (`75`, `36`, `37`).
2. **M117.T2 — `S1 <-> S6` Upper (`check_track2_k3_exclusion.py`, `PASS`, `kraw_err=1.11e-16`):** Exact `(w_1,w_2,w_3)` $L^2$ split (`E_{w_3>0}: 0.4808 -> 0.9523`), `(C6)` LP equality `H_2^LP(C1-C6) = H_2^LP(C1-C5)` (`gap=0.000000`, $n=2..8$), and explicit all-$n$ Delsarte product mixture $p_{\mathrm{mix}} = (1-\alpha)(q^*)^{\otimes n} + \alpha(q_{\gamma_0})^{\otimes n}$ hitting $H_2^{\mathrm{fiber}} = 0.313000/n \to 0$ (3-comp `0.003511` at `g_Ocean`) while obeying ALL `(C1)-(C6)` + $7^n$ Booleanity + $\vartheta'=\vartheta_7^n$.
3. **M117.T3 — `S4` Lower (`check_track3_sep16_renewal.py`, `PASS`, `1.785s`):** Exact `ACT16` edge `(9,14)`, non-interval `364`-clique (`+11`), strict `m=2` 2-gate `ACT16` renewal (`363.412263`, `+0.008269` over `SEP16`), proved 1-gate & 2-gate `m=2` Collatz–Wielandt ceilings (`<= alpha_G` even when `N+A+O=503`), `M3` tightness (`367` exact), and exact `d6_M1120` rigidity (`0` swaps across `1,364` pairs; LNS holds at `1,120`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M117.T1.1` (Joint `(D_5 wr S_4) x W(E_6)` Schrijver+eq SDP `85.0554`, `3.0063x` Shrink)** | `numerical` | `TRACK1_OPUSA_685_INTEGRALITY.md` | `checks/check_track1_opusa_685.py` | `4` real witnesses, `IS_6: 85.0010` |
| **`M117.T1.2` (Exact `3*IS_25` Remainder Excess Theorem `8.2837x`)** | `computer-assisted (exact arithmetic)` | `TRACK1_OPUSA_685_INTEGRALITY.md` | `checks/check_track1_opusa_685.py` | `kf4` residual `4.44e-16`, `14` profiles |
| **`M117.T1.3` (Exact `alpha_2(C_5 x G_{27}) = 6` & `216v` Spectrum)** | `computer-assisted (exact arithmetic)` | `TRACK1_OPUSA_685_INTEGRALITY.md` | `checks/check_track1_opusa_685.py` | `6,480` ordered pairs, `I_6` profiles |
| **`M117.T1.4` (Zero-Matmul `216`-Bit SA on `2`-Set / `[6,85]` Templates)** | `computer-assisted (exact arithmetic)` | `TRACK1_OPUSA_685_INTEGRALITY.md` | `checks/check_track1_opusa_685.py` | `75`, `36`, `37` |
| **`M117.T2.1` (Exact `(w_1,w_2,w_3)` $L^2$ Split & 1-Coord Edge Identities)** | `proved (written proof, independently reviewed)` | `TRACK2_K3_EXCLUSION_H2FIBER.md` | `checks/check_track2_k3_exclusion.py` | `I_3..d6_1109`, `C5_2..P17_2`, `W32.3` |
| **`M117.T2.2` (Full Delsarte `(C6)` LP Equality `gap = 0.000000`)** | `refuted` | `TRACK2_K3_EXCLUSION_H2FIBER.md` | `checks/check_track2_k3_exclusion.py` | $n=2..8$ LP + $n=6..9$ 2-shell |
| **`M117.T2.3` (All-$n$ Delsarte Product Mixture $p_{\mathrm{mix}}$ $\to 0.313/n$)** | `proved (written proof, independently reviewed)` | `TRACK2_K3_EXCLUSION_H2FIBER.md` | `checks/check_track2_k3_exclusion.py` | `7^3` FFT edge err `2.11e-16` |
| **`M117.T2.4` (Krawtchouk DP vs `7^d` FFT Verification)** | `computer-assisted (exact arithmetic)` | `TRACK2_K3_EXCLUSION_H2FIBER.md` | `checks/check_track2_k3_exclusion.py` | `max_err = 1.11e-16` |
| **`M117.T3.1` (`SEP16` vs `ACT16` Edge `(9,14)` & Non-Interval `364`-Clique)** | `computer-assisted (exact arithmetic)` | `TRACK3_SEP16_MULTIGATE_RENEWAL.md` | `checks/check_track3_sep16_renewal.py` | `d6_M1120`, `d6_M1119` |
| **`M117.T3.2` (Strict `m=2` Multi-Gate `ACT16` `363.412263` & `SEP16` Renewal)** | `computer-assisted (exact arithmetic)` | `TRACK3_SEP16_MULTIGATE_RENEWAL.md` | `checks/check_track3_sep16_renewal.py` | `t-3 -> t`, `2` neg traps, CRT `1999` |
| **`M117.T3.3` (1-Gate & 2-Gate `m=2` Collatz–Wielandt Ceilings & `M3` Tightness)** | `proved (written proof, independently reviewed)` | `TRACK3_SEP16_MULTIGATE_RENEWAL.md` | `checks/check_track3_sep16_renewal.py` | `1,299`/`1,634`/`882` scans, `N+A+O=503` |
| **`M117.T3.4` (`d6_M1120` Zero-Matmul Rigidity `0` Swaps & LNS Audit)** | `computer-assisted (exact arithmetic)` | `TRACK3_SEP16_MULTIGATE_RENEWAL.md` | `checks/check_track3_sep16_renewal.py` | `1,364` `S`-pairs, LNS `1,120` |

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move117-opusa-685-k3excl-sep16/checks/check_track1_opusa_685.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move117-opusa-685-k3excl-sep16/checks/check_track2_k3_exclusion.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move117-opusa-685-k3excl-sep16/checks/check_track3_sep16_renewal.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B scripts/calibration_suite.py --selftest
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/repo_health.py
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --check
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/research_index.py --check
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/repo_layout_check.py
```

## Closing summary

Move 117 leaves the certified corridor unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`) while driving all three surviving fronts sharply forward: Track 1 pushes `[6,85]` `3.01x` closer to closure (`85.0554`, `IS_6: 85.00095`) via the joint `(D_5 wr S_4) x W(E_6)` Schrijver+eq SDP and proves exact `3*IS_25` excess exclusion + `alpha_2(C_5 x G_{27}) = 6`; Track 2 seals every linear-in-$p(k)$ approach to $H_2^{\mathrm{fiber}} \ge c > 0$ (including full Delsarte `(C6)`) via an explicit all-$n$ product mixture hitting `0.313/n -> 0`, forcing nonlinear $\{0,1\}$-integrality; Track 3 uncovers `ACT16` edge `(9,14)` and a non-interval `364`-clique, certifies 2-gate `m=2` renewal `363.412263`, proves 1-/2-gate `m=2` ceilings $\le \alpha_G$ even when `N+A+O=503`, and certifies exact `d6_M1120` swap rigidity.
