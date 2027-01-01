# Move 116 — Opus Thm A `n_1 >= 5`, Global `T_c / bar_eta -> H_2^{fiber}`, & `d = 6` Non-`baseR5` Cavities / `m = 2` Lookahead

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2027-01-01 |
| Question | Fast Move 116: Opus Thm A `n_1 >= 5` completion on $C_5^{\boxtimes 4} \boxtimes G_{27}$, global-cardinality `T_c / bar_eta -> H_2^{fiber}`, and `d >= 6` non-`baseR5` collective cavities / `m = 2`-lookahead renewal |
| Builds on | [`move115`](../2027-01-01_move115-tunneling-h2fiber-wittcarry-opusa/README.md), [`move114`](../2027-01-01_move114-wake-anticonc-krein4-nonperfect-renewal/README.md), [`calibration_suite.py`](../../../scripts/calibration_suite.py) |
| Assumption it breaks | (1) **Track 1 (`S3` Upper):** Tightens Move 115's non-extremal `W(E_6)` coherent-algebra PSD certificate to close `n_1 <= 5` unconditionally and expose the single-shot `alpha_1^2 <= 1/9` barrier. (2) **Track 2 (`S1 <-> S6` Upper):** Replaces uncoupled local `M115.T1` tube/first-moment bounds with global cardinality $|I_n| \ge \vartheta_7^{(1-\delta)n}$, Booleanity envelope $\pi_{\mathrm{IS}}(k) \le e^{-ng_n}\tilde{\lambda}(k)$, and exact $k$-tube Parseval coupling. (3) **Track 3 (`S4` Lower):** Breaks Move 114's fixed `baseR5` ($\Delta d \le 5$) 7-sheet and 1-step ($t-2 \to t$) Markov assumptions via non-`baseR5` $\Delta d = 6$ collective cavities (`d6_M1120`) and strict `m = 2`-lookahead ($t-3 \to t$) renewal matrices `M_d`. |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`).
- **Execution:** Fast mode (`3` lean parallel workers + `1` independent fast adversarial auditor; zero-matmul bitshift/XOR/`int.bit_count()`/`uint8 Z/256Z` combinatorial kernels; `0%` `wick` CPU protecting `r4`).
- **Next exact targets:** (1) Close the sole surviving `n_1 = 6` profile `[6,85,0,0,0,0,0]` on $C_5^{\boxtimes 4} \boxtimes G_{27}$ via $C_5^{\boxtimes 4}$ multi-fiber / Fourier–Lovász excess integrality (`<= 524/11025`); (2) inject physical-space edge exclusion ($k_j = \pm 3$ cancellation) beyond `(C1)-(C5)` to lift $H_2^{\mathrm{fiber}}$ above $B_{\mathrm{Bool}}(g) \to 0$; (3) build multi-gate non-`baseR5` substitution graphs (`SEP16` from `d6_M1120`) escaping the single-gate `367.0` Collatz–Wielandt ceiling toward `1198`.

### Independent question

Building on Move 116's verified closures (`n_1 <= 5` closed on $C_5^{\boxtimes 4} \boxtimes G_{27}$ leaving unique `[6,85,0,0,0,0,0]`, 2-shell `(C1)-(C5)` counter-model hitting $H_2^{\mathrm{mix}} \to B_{\mathrm{Bool}}(g) \to 0$, and Collatz–Wielandt all-lookahead `baseR5` ceiling $\le 367.0$): (1) does $C_5^{\boxtimes 4}$ Fourier–Lovász excess integrality (`<= 524/11025`) rule out `[6,85,0,0,0,0,0]` unconditionally; (2) can physical-space edge exclusion ($k_j = \pm 3$ cancellation) force $H_2^{\mathrm{fiber}}(I_n^*) \ge c > 0$ uniformly in $n$; and (3) can multi-gate non-`baseR5` `SEP16` renewal seeded from `d6_M1120` (`61/353 = 0.172805`) beat Interpolated Ocean (`3.258858884021`)?

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | Move 116 status, Current decision, Evidence, Claims, Reproduction | yes |
| `phase1_moves/TRACK1_OPUSA_N1_COMPLETION.md` | Track 1 (`S3`): `n_1 <= 5` closure, sole `n_1 = 6` profile `[6,85]`, Fourier–Lovász excess | yes |
| `phase1_moves/TRACK2_GLOBAL_TC_H2FIBER.md` | Track 2 (`S1 <-> S6`): $k$-tube Parseval, $B_{\mathrm{Bool}}(g)$, 2-shell `(C1)-(C5)` refutation | yes |
| `phase1_moves/TRACK3_D6_CAVITIES_LOOKAHEAD.md` | Track 3 (`S4`): `d6_M1120` (`7.93x` `baseR5`), `m=2` `SEP7`, All-Lookahead Conservation Law | yes |
| `checks/check_track*.py` | Standalone single-threaded zero-matmul verifiers (`PASS`) | yes |
| `data/track*.json` | Curated certificates (`allow_nan=False`) | yes |
| `runs/SUMMARY.md` | Consolidated verification summary | yes |

## Evidence

1. **M116.T1 — `S3` Upper (`check_track1_opusa_n1.py`, `PASS`):** Exact integer PSD certificate in `324`-orbital $W(E_6)$ coherent algebra (`u=(623/1000,1,158/125,3/2)`, `t_q=35001/10000`, Neumann ratio `0.54105427 < 1`, `27`-digit exact Gershgorin margin) closes all $n_1 \le 5$ unconditionally, forcing $n_1 \ge 6$ (`[6,85,0,0,0,0,0]` unique at $n_1=6$, `[7,83,1,0,0,0,0]` unique at $n_1=7$), proves single-shot `alpha_1^2 <= 1/9` barrier (`524/3 = 174.667 < 175`), `C_5 x G_{27}` `HiGHS` caps `{0:13,1:13,2:12,3:12,4:9,5:5}`, `K_2`-strip bound `(14/9)n_1 + (4/9)E_j(U_1) <= 175*sqrt(5)`, and $C_5^4$ Fourier–Lovász excess `<= 524/11025`.
2. **M116.T2 — `S1 <-> S6` Upper (`check_track2_global_tc_h2fiber.py`, `PASS`):** Exact $k$-tube Parseval identity sharpens `T_1` by `3.6380x` (`4.0326x` at `bar_eta=0.0978347`; exact zero-tunneling floor `0.02948900`) and kills all $T_k$ for $w > 0.87036190$. Proves exact finite-$n$ Booleanity bound $B_{\mathrm{Bool}}(g) \sim g\ln(1/\tilde{\lambda}_1)/\ln(1/g)$ (`0.00052554` at `g_Ocean`), eliminates fixed low-rate counter-models for $\delta < 0.02815012$, and refutes `(C1)-(C5)` alone via a 2-shell Boolean-admissible PMF hitting $H_2^{\mathrm{mix}} \to B_{\mathrm{Bool}}(g) \to 0$.
3. **M116.T3 — `S4` Lower (`check_track3_d6_cavities.py`, `PASS`, `5.066s`):** Pure bitmask + `uint8 Z/256Z` audit exhibits non-`baseR5` `d6_M1120` (`M=1120`, `16/28` masks, `61/353 = 0.172805` — `7.93x` `baseR5`, `66.8%` of Ocean's `0.258859`, `238` `1`-blockers). Proves `(C1')+(C2')+(C3')` $t-3 \to t$ soundness, Rank-2 `m=2` collapse, builds `M_d_sep7_m2_5st` (`366.882522`) & `6st` (`366.891225`), and proves the Collatz–Wielandt All-Lookahead `m >= 1` Conservation Law ($\rho(M^{(m)}) < \rho(M_\infty) \le \alpha$ for single-gate `baseR5`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M116.T1.1` (`n_1 <= 5` Closed, Unique `[6,85]`/`[7,83,1]`, `alpha_1^2 <= 1/9` Barrier)** | `computer-assisted (exact arithmetic)` | `TRACK1_OPUSA_N1_COMPLETION.md` | `checks/check_track1_opusa_n1.py` | `G_27`, `vartheta'(G_27)=9`, `rk=7` |
| **`M116.T1.2` (`C_5 x G_{27}` MILP Caps & `K_2`-Strip Bound)** | `computer-assisted (exact arithmetic)` | `TRACK1_OPUSA_N1_COMPLETION.md` | `checks/check_track1_opusa_n1.py` | `C_5 = sqrt(5)`, `deg70`/`deg72` |
| **`M116.T1.3` ($C_5^4$ Fourier–Lovász Excess `<= 524/11025` & `150v` Anatomy)** | `computer-assisted (exact arithmetic)` | `TRACK1_OPUSA_N1_COMPLETION.md` | `checks/check_track1_opusa_n1.py` | `deg70`, `w150_2set`, `160` zero modes |
| **`M116.T1.4` (Zero-Matmul Bitmask SA on $C_5^{2,4} \boxtimes G_{27}$)** | `computer-assisted (exact arithmetic)` | `TRACK1_OPUSA_N1_COMPLETION.md` | `checks/check_track1_opusa_n1.py` | `26 <= 30`, `150` |
| **`M116.T2.1` ($k$-Tube Parseval `3.6380x` `T_1` Tightening & $w_{\mathrm{crit}}=0.8704$)** | `proved (written proof, independently reviewed)` | `TRACK2_GLOBAL_TC_H2FIBER.md` | `checks/check_track2_global_tc_h2fiber.py` | `I_3..d6_1109`, `C5_2..P17_2` |
| **`M116.T2.2` (Exact Finite-$n$ Booleanity Bound $B_{\mathrm{Bool}}(g)$)** | `proved (written proof, independently reviewed)` | `TRACK2_GLOBAL_TC_H2FIBER.md` | `checks/check_track2_global_tc_h2fiber.py` | `g_Ocean`, `C5_tree5/7/9` |
| **`M116.T2.3` (Global-Cardinality $\delta < 0.02815$ Elimination of Fixed Low-Rate Models)** | `computer-assisted (exact arithmetic)` | `TRACK2_GLOBAL_TC_H2FIBER.md` | `checks/check_track2_global_tc_h2fiber.py` | `PTS32`, `I10_sq`, `bundle_1089` |
| **`M116.T2.4` (2-Shell Boolean-Admissible `(C1)-(C5)` Counter-Model $\to 0$)** | `refuted` | `TRACK2_GLOBAL_TC_H2FIBER.md` | `checks/check_track2_global_tc_h2fiber.py` | `C5_2..P17_2=0`, `C9_3_I64` |
| **`M116.T3.1` (Non-`baseR5` `d6_M1120` `61/353 = 0.172805` = `7.93x` `baseR5`)** | `computer-assisted (exact arithmetic)` | `TRACK3_D6_CAVITIES_LOOKAHEAD.md` | `checks/check_track3_d6_cavities.py` | `d6_1109`, dual-bulk `1101` |
| **`M116.T3.2` (`m=2` `(C1')+(C2')+(C3')` Soundness & Rank-2 Collapse)** | `proved (written proof, independently reviewed)` | `TRACK3_D6_CAVITIES_LOOKAHEAD.md` | `checks/check_track3_d6_cavities.py` | `1,000` random `C_7` trials |
| **`M116.T3.3` (Strict `m=2` `SEP7` Renewal `366.882522` / `366.891225`)** | `computer-assisted (exact arithmetic)` | `TRACK3_D6_CAVITIES_LOOKAHEAD.md` | `checks/check_track3_d6_cavities.py` | `t-3 -> t` + 2 neg traps |
| **`M116.T3.4` (Collatz–Wielandt All-Lookahead `m >= 1` Conservation Law)** | `proved (written proof, independently reviewed)` | `TRACK3_D6_CAVITIES_LOOKAHEAD.md` | `checks/check_track3_d6_cavities.py` | `m=1..4` + `SEP7` BnB |

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/checks/check_track1_opusa_n1.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/checks/check_track2_global_tc_h2fiber.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/checks/check_track3_d6_cavities.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B scripts/calibration_suite.py --selftest
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/repo_health.py
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --check
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/research_index.py --check
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/repo_layout_check.py
```

## Closing summary

Move 116 leaves the certified corridor unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`) while executing in ~13 minutes total via fast-mode zero-matmul workers + independent adversarial audit: Track 1 unconditionally closes all $n_1 \le 5$ mixed-size codes on $C_5^{\boxtimes 4} \boxtimes G_{27}$ (leaving unique `[6,85]` at $n_1=6$ and `[7,83,1]` at $n_1=7$); Track 2 tightens `T_1` by `3.64x`, proves the exact Booleanity bound $B_{\mathrm{Bool}}(g)$, and pins the exact missing ingredient to physical-space edge exclusion ($k_j = \pm 3$ cancellation); Track 3 exhibits `d6_M1120` (`7.93x` `baseR5` cavity ratio), constructs strict `m=2` `SEP7` renewal matrices (`366.891225`), and proves the Collatz–Wielandt All-Lookahead Conservation Law closing every single-gate `baseR5` renewal matrix at $\le 367.0$.
