# Move 123 — Quadratic Bridge $E_{(q^2+1)/q}$, `d = 3` Multi-Cycle Potential Scaling & Exact `3`-Factor Synergy

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Study the infinite quadratic linear-subgroup family $E_{(q^2+1)/q} \le_{\mathrm{cohom}} C_{2q+1}$ (extending $C_5 = E_{5/2}$ through $E_{10/3} \le C_7$, $E_{17/4} \le C_9$, $E_{26/5} \le C_{11}$), test whether `E_{11/3}` / `E_{10/3}` stay flat at `d = 3`, exhibit the explicit `C_9^3` off-$I$ tiling witness, resolve `C_5^2 × C_{11}`, `C_5 × C_7 × C_9`, `C_5 × C_7 × C_{11}` exactly, and measure Marton curvature scaling across `C_5..C_{13}` |
| Builds on | [`move122`](../2027-01-01_move122-odd-cycles-c5-c7-c11-obstruction-sandwich/README.md) |
| Assumption it breaks | Explains **why** `C_5` and `d = 2` `E_{10/3}, E_{11/3}` look artificially flat (exact $4(q-1)$ dual-subgroup mode annihilation!) and demonstrates directly at `d = 3` that both break flat-potential behavior immediately; resolves exact 3-factor cross-cycle synergy beyond 2-factor $K_2$-fiber caps. |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 123 results ([`REPORT_M123_QUADRATIC_BRIDGE_D3.md`](REPORT_M123_QUADRATIC_BRIDGE_D3.md)):**
  - **Theorem 123.1 (`proved (written)`):** For all $q \ge 2$ ($p = q^2 + 1$), $S_q = \{(a, qa \bmod p)\}$ is a $p$-IS of $E_{p/q}^{\boxtimes 2}$ and $E_{(q^2+1)/q} \le_{\mathrm{cohom}} C_{2q+1}$ (explicit Vince floor map verified for `q = 2..8`, with exact $\alpha_2 = q^2 + 1$ for `q = 2..8` and exact $\alpha_4(E_{10/3}) = 100$).
  - **Theorem 123.2 (`proved (written)`):** Exact Parseval Deficit & Dual-Subgroup Mode Annihilation Law (`err <= 5.4e-16`), explaining why `E_{(q^2+1)/q}` annihilates $4(q-1)$ dual modes and stays flat at `d = 2` (`D_KL/d <= 2e-6`).
  - **`d = 3` flatness collapse:** Both `E_{11/3}` (`0.000865 -> 0.003800`, `4.39×`) and `E_{10/3}` (`0.000002 -> 0.002622`, `1,311×`) blow up at `d = 3`, while `C_5..C_{11}` `D_KL/d` tracks deficit `1 - |S|/vt^3`.
  - **Composite `C_9^3` off-$I$ tiling & `3`-factor synergy:** Explicit `C_9^3` 4-point IS around `(0,0,0) ∉ I` hits $\psi^{(9)}(0) = 3u_1(9)^2 + u_1(9)^3 = 1.000000000000000$. Exact `HiGHS` MILP proves **`C_5^2 × C_{11} = 25` (`0` synergy)** while **`C_5 × C_7 × C_9 = 30` (`+2`)** and **`C_5 × C_7 × C_{11} = 37` (`+2`)**!
  - **Marton curvature climb (`C_5..C_{13}`):** Cosine-mode ratio $c_\lambda / (\frac{1}{2}H'')$ climbs monotonically `0.4722 → 0.5724 → 0.6107 → 0.6295 → 0.6401`.
- **Next step (`Move 124`):** Extract the explicit **`C_5 × C_7 × C_9 = 30`** and **`C_5 × C_7 × C_{11} = 37`** witness structure (why `C_5 × C_7` beats trivial product gluing by `+2` on BOTH `C_9` and `C_{11}` while `C_5^2` gains `0` on `C_{11}`!), AND test whether `C_5 × C_7` lifts `C_7^2` or `C_7^3` / `E_{10/3}` via cross-cycle gluing!

### Independent question

What geometric mechanism lets `C_5 × C_7` (`alpha = 7`) gain `+2` extra codewords against **both** `C_9` (`28 -> 30`) and `C_{11}` (`35 -> 37`) in exact `3`-factor products while `C_5^2` gains `0` against `C_{11}` (`25 -> 25`), and does that same cross-cycle gluing generalize to `C_5 × C_7 × C_p` for larger odd $p$?

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M123_QUADRATIC_BRIDGE_D3.md` | Written proofs of Theorems 123.1–123.2 and all verified Track 1 & 2 tables | yes |
| `checks/check_track1_quadratic_epq_family.py` | Track 1 standalone verifier (`PASS`, `exit 0` under `-W error`, `0.73s`) | yes |
| `checks/check_track2_odd_cycles_d3_and_3products.py` | Track 2 standalone verifier (`PASS`, `exit 0` under `-W error`, `47.28s`) | yes |

## Evidence

1. **Theorem 123.1 (`check_track1_quadratic_epq_family.py` Part 1A, `PASS`):** All `q = 2..8` linear-subgroup ISs verified, exact Vince floor map $E_{(q^2+1)/q} \le_{\mathrm{cohom}} C_{2q+1}$ verified, exact $\alpha_2 = q^2+1$ (`q = 2..8`), exact $\alpha_4(E_{10/3}) = 100$ (`vt^4 = 100.62209 < 101`).
2. **Theorem 123.2 (`Part 1B`, `PASS`):** Exact Parseval Deficit Identity verified to `<= 5.4e-16` across `E_{5/2}, E_{10/3}, E_{11/3}, E_{17/4}, E_{26/5}, E_{37/6}`; `4(q-1)` dual modes annihilated on $E_{(q^2+1)/q}$ (`D_KL/d <= 2e-6`).
3. **`E_{10/3}` higher powers (`Part 1C`, `PASS`):** Exact `d = 2` MILP `10`; exhaustive modular `d = 3`: `M = 30, w = (1, 3, 9)`; no modular beat found at `d = 5` (`[315, 318]`) or `d = 6` (`[1000, 1009]`).
4. **`d = 3` scaling (`check_track2_odd_cycles_d3_and_3products.py` Part 2A, `PASS`):** `E_{11/3}` jumps `0.000865 -> 0.003800` (`4.39×`), `E_{10/3}` jumps `0.000002 -> 0.002622` (`1,311×`); `C_5: 0.006507`, `C_7: 0.004900`, `C_9: 0.004033`, `C_{11}: 0.002149`.
5. **Composite tiling & `3`-factor synergy (`Parts 2B–2D`, `PASS`):** Explicit `C_9^3` off-$I$ tiling witness (`3u_1^2 + u_1^3 = 1`); exact `C_5^2 × C_{11} = 25`, `C_5 × C_7 × C_9 = 30` (`+2`), `C_5 × C_7 × C_{11} = 37` (`+2`); Marton cosine-mode ratio climbs `0.4722 -> 0.6401` (`C_5..C_{13}`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M123.1` (Theorem 123.1: $E_{(q^2+1)/q} \le_{\mathrm{cohom}} C_{2q+1}$, $\alpha_2 = q^2+1$, $\alpha_4(E_{10/3}) = 100$)** | `proved (written)` | `REPORT_M123_QUADRATIC_BRIDGE_D3.md` §1 | `check_track1_quadratic_epq_family.py` Part 1A | `q = 2..8` |
| **`M123.2` (Theorem 123.2: Exact Parseval Deficit & $4(q-1)$ Dual-Mode Annihilation)** | `proved (written)` | `REPORT_M123_QUADRATIC_BRIDGE_D3.md` §2 | `check_track1_quadratic_epq_family.py` Part 1B | `E_{5/2}..E_{37/6}`, `E_{11/3}` |
| **`M123.3` (`d = 3` Collapse of `E_{10/3}`/`E_{11/3}` Flatness & `C_9^3` Off-$I$ Tiling Witness)** | `computer-assisted (exact arithmetic)` | `REPORT_M123_QUADRATIC_BRIDGE_D3.md` §3.1–3.2 | `check_track2_odd_cycles_d3_and_3products.py` | `C_5, C_7, C_9, C_{11}, E_{10/3}, E_{11/4}, E_{11/3}` |
| **`M123.4` (Exact `C_5^2×C_{11}=25`, `C_5×C_7×C_9=30`, `C_5×C_7×C_{11}=37` & Marton Curvature Climb)** | `computer-assisted (exact arithmetic)` | `REPORT_M123_QUADRATIC_BRIDGE_D3.md` §3.3–3.4 | `check_track2_odd_cycles_d3_and_3products.py` | `C_5..C_{13}` |

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move123-quadratic-bridge-and-odd-cycle-d3-synergy/checks/check_track1_quadratic_epq_family.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move123-quadratic-bridge-and-odd-cycle-d3-synergy/checks/check_track2_odd_cycles_d3_and_3products.py
```

## Closing summary

*(Closed 2027-01-01 — superseded by [`move124`](../2027-01-01_move124-odd-cycle-slack-invariant-and-all-p-phase-laws/README.md), which resolved `C_5^2 ⊠ C_p` and `C_5 ⊠ C_7 ⊠ C_p` for **all** odd $p \ge 3$ via the exact odd-cycle compatibility slack invariant $\sigma_{\mathrm{odd}}(G)$.)*
