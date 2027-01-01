# Move 119 — Galois Co-PSD Umbrella, `M100` 2-Site Selective Erasure, & `M100 G273 / HOST_LOSS` Weighted Slope

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Three zero-duplication attacks (after killing duplicate `coupled_3wave` / `Track W` / `Q_H^3` drafts): (1) Galois Co-PSD umbrella ($\sigma_1 \leftrightarrow \sigma_3$) intertwining, (2) `M100 RESET.md` 1–2-site word-dependent selective erasure on incidence-minimal witnesses, and (3) `M100 G273 / HOST_LOSS` multi-step weighted slope $F_b = g - b e$ on high-imperfection hosts & coupled 7-fiber contact converse |
| Builds on | [`move118`](../2027-01-01_move118-atg-mod2haemers-galois-ocean/README.md), [`RESET.md`](../2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/RESET.md), [`G273.md`](../2026-12-28_move100-cross-disciplinary-blackboard/G273.md), [`HOST_LOSS.md`](../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/HOST_LOSS.md) |
| Assumption it breaks | Drops `Ocean` `10^{-14}` polishing and tests: (1) coupling BOTH PSD embeddings of primal $U_7^{\mathrm{umbrella}}$ (`{0,±3}` vs `{0,±2}`), (2) allowing 2 word-dependent erasures per word beyond `G40`'s 1-erasure cap, and (3) multi-step tables on high-imperfection hosts + simultaneous 7-fiber cyclic contact cuts beyond `CONTACT_ODDS.md`. |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Pivot (Move 120):** Stop multi-track sprints and `C_7` brute-force relaxation loops. Move to **one single, slow, theorem-first question**: the smooth $O(t^2)$ peak vs. linear $O(|t|)$ kink of $C(C_5, Q_t)$ on the $\sigma$-antisymmetric line $Q_t = \frac{1}{5}(1, 1+t, 1-t, 1-t, 1+t)$ (building on the exact $\sigma$-invariant law $C(C_5, P_a) = \lambda(C_5, P_a) = \frac{1}{2}H(P_a)$).

### Independent question

Can any maximum-size optimal independent set of $C_5^{\boxtimes m}$ (`|S| = 5^{m/2}`, including `C_5^4` linear and nonlinear keyed-flat / switched chiral `25`-ISs) tilt smoothly into the $\sigma$-antisymmetric line $Q_t = \frac{1}{5}(1, 1+t, 1-t, 1-t, 1+t)$ with $C'(0) = 0$ ($\operatorname{Var}(\phi) > 0$), or does exact rigidity force a linear $O(|t|)$ kink on every optimal finite-block code?

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | Move 119 status, Current decision, Evidence, Claims, Reproduction | yes |
| `phase1_moves/TRACK1_GALOIS_COPSD_UMBRELLA.md` | Track 1: Galois Co-PSD umbrella, `U_1 U_3` rank-1, `H_13`, minor-product & SDP closures | yes |
| `phase1_moves/TRACK2_SELECTIVE_ERASURE_2SITE.md` | Track 2: `M100 RESET.md` 1–2-site selective erasure MILP + `I_367` threshold | yes |
| `phase1_moves/TRACK3_SLOPE_FB_HIGH_IMP_HOSTS.md` | Track 3: `M100 G273 / HOST_LOSS` `imp(H)`, `b*(d) <= 0.5357`, `emb4` 7-fiber refutation | yes |
| `checks/check_track*.py` | Standalone single-threaded verifiers (`PASS`) | yes |

## Evidence

1. **M119.T1 — Galois Co-PSD Umbrella (`checks/check_track1.py`, `PASS`, `46s`):** Proves `U_1 U_3 = (vt_1 vt_3 / 7) J` (rank-1, `2.22e-16`) and `H_13 = U_1 o U_3 > 0` (`op = 2.109916 = vt(C_7bar)`). Closes Co-PSD, Schur–Hadamard, Dual-`M_3`, all valid Boolean-Schur operator caps (`CLARABEL`+`SCS` hit exact `vt_7^n` with positive slack on `P_opt`), free `K`-valued Co-PSD, Banaszczyk `O_K`-trace, and `|N(D)| >= 1` minor-product relaxations (`M118` `B_2+C_2` and `p_mix` pass every valid cap).
2. **M119.T2 — `M100 RESET.md` 2-Site Selective Erasure (`checks/check_track2.py`, `PASS`, `100.41s`):** Exact HiGHS MILP + `Fraction` verification on `I_5` (`r_min^(1)=5/2, r_min^(1,2)=sqrt(5)`), `I_10` (proper erasures falsified: `10/3 > T_HI`; unrestricted `sqrt(10)`), `RECYCLE` (`k=1: r<=2.0714`, `k=2: r<=1.7029`), `I_3`, `PTS30`, `PTS32` (`3.0`), `I_33` (`3.3000`), mixed-length `I_33-drop9/12` & `I_108-drop70`, `I_108` (`1`-site fails `3.375`, `2`-site clears `sqrt(10.8)=3.2863`), and **`I_367`** (provably survives every fixed `2`-site puncture: `sqrt(367/33)=3.3348 > T_HI`; local mixed-mask swaps & `24x20k` SA hit no descent, isolating `I_367` as the exact threshold case).
3. **M119.T3 — `M100 G273 / HOST_LOSS` Weighted Slope & 7-Fiber Converse (`checks/check_track3.py`, `PASS`, `15s`):** Exact `M100` calibration (`beta=0.652930`, `B=41/61`, `I_crit(d=1)=1.105710`). Non-uniform `imp(H)` strictly beats VT on `C_5^2` (`3/2`) and `G_27` (`8/5`, Clebsch `SRG(16,5,0,2)`). Physical `opt_b*` peaks at `I_367` (`0.535715`, gap `+0.1172` to `beta`); 1–3 step tables on `C_5, C_7, C_5^2, G_27` stay below `chif_bar(H)` (`rho <= 0.98397`). **Refutes** pure simultaneous 7-fiber cyclic contact coupling for all `b < 1` via explicit minimal embedding `C_7bar -> C_7^4` (`emb4`, verified across `67,228` maps) obeying all 7 matchings + exact `alpha_w(C_7bar)=1=B` with `F_{0.6529}=+0.05351 > 0`.

*(Audit note: Move 119 killed two initial duplicate drafts (`coupled_3wave` / `Track W` / `Q_H^3`) mid-run and replaced them cleanly with verified zero-duplication Tracks 2 & 3 above.)*

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M119.T1.1` (`U_1 U_3` Rank-1, `H_13` PSD, & Co-PSD / Boolean-Schur / Minor Closure)** | `proved (written)` | `TRACK1_GALOIS_COPSD_UMBRELLA.md` | `checks/check_track1.py` | `C_5^2`, `C_5^4` KF, `I_3..d6_M1120`, `B_2+C_2` |
| **`M119.T2.1` (Proper 1–2-Site Erasure Falsified on `I_10` & `I_367` Fixed-2-Site Resistance)** | `computer-assisted (exact arithmetic)` | `TRACK2_SELECTIVE_ERASURE_2SITE.md` | `checks/check_track2.py` | `I_5`, `RECYCLE`, `I_10..I_367`, `PTS30/32` |
| **`M119.T3.1` (Non-Uniform `imp(H)` on `C_5^2`/`G_27` & `opt_b* <= 0.5357` Slope Audit)** | `computer-assisted (exact arithmetic)` | `TRACK3_SLOPE_FB_HIGH_IMP_HOSTS.md` | `checks/check_track3.py` | `M100` `beta/B`, `C_5..C_11`, `I_3..d8_M12143` |
| **`M119.T3.2` (Explicit `C_7bar -> C_7^4` Refutation of Simultaneous 7-Fiber Contact Converse)** | `refuted` | `TRACK3_SLOPE_FB_HIGH_IMP_HOSTS.md` | `checks/check_track3.py` | `67,228` maps, `F_{0.6529}=+0.05351` |

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5/checks/check_track1.py && \
  python3 -B -W error research/08_open_exploration/2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5/checks/check_track2.py && \
  python3 -B -W error research/08_open_exploration/2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5/checks/check_track3.py
```
