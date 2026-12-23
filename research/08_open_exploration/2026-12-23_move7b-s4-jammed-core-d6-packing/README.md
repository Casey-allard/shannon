# Move 7b — `deg1 = 0` Jammed Core Audit & Equal-Budget `d = 6` (`3+3`) Cavity Packing (`S4`)

| Field | Value |
| :--- | :--- |
| Status | **closed — `OVERALL: PASS | failed=[]` (`15/15` checks, zero conflicts by both Kronecker & direct pairwise); CLEAN `CLOSE` per A2's Move 7b rule (`orb 467/928` stay frozen at `1,089` vs `503×503: 1,091`; `deg1 = 0` vanishes past `d = 3`)** |
| Date | 2026-12-23 |
| Seam | **`S4`** (Convocation 3 `#2` Move 7b — diagnostic / lower-bound only) |
| Question | Are `deg1 = 0` jammed `I_33` orbits (`orb 467, 928`) isolated in `1`-swap/`2`-swap reconfiguration, and do they yield stronger `d = 6` (`3+3`) cavity packings than loose `orb 0/503` (Lean record `1,120`)? |
| Scripts & data | [`move7b_jammed_d6.py`](move7b_jammed_d6.py) (`11.76 s`, single-threaded, `< 30 MB` RAM) · [`move7b_results.json`](move7b_results.json) (`36.9 KB`) |
| Verifier | [`checks/verify_move7b.py`](checks/verify_move7b.py) — **`OVERALL: PASS | failed=[]`** (`15/15` zero-shared-code checks). |

## Headline Verdict (`CLOSE`)

1. **`orb 467` & `orb 928` are completely 2-swap rigid — and `orb 467` is the unique `stab = 6` orbit in all 1,016 `I_33` orbits:**
   - Full `1,016`-orbit stabilizer distribution: `{1: 1011, 2: 1, 3: 3, 6: 1}`.
   - Both `deg1 = 0` orbits (`467, 928`) have **`1-swap = 0`, `strict 2->2 = 0` (`0/528` pairs!), `2->3 = 0`**.
2. **Exact `d = 6` (`3+3`) product jamming theorem verified:**
   - For any `A, B subseteq V(C_7^3)` of size `33`, `deg_{A×B}(x, y) = closed_deg_A(x) * closed_deg_B(y)`, so `deg1(A × B) = (33 + deg1(A)) * (33 + deg1(B)) - 1089` (and `deg0 = 0`).
   - Verified identically via pure Kronecker `W1(1.0)` matvec: `0` on `467×467`, `928×928`, `467×928`; `355` on `0×0`; `675` on `503×503`.
3. **Jamming HURTS `d = 6` cavity packing — `CLOSE` per A2's Move 7b rule:**
   - Under identical equal-budget LNS (`2` seeds × `1,200` iters, `k in {3,4,6,8,10,12}`), all three `deg1 = 0` cores (and `0×0`) stayed frozen at **`1,089 (+0)`**; only the loosest core **`503 × 503` (`deg1 = 675`)** gained (**`1,091 (+2)`**, `fd1 = 377`, `fd2 = 7,366`, still well below Lean's `1,120`).
   - Combined with Move 8a's `deg1` audit (`I_108: deg1 = 4, 6`; `I_367: 0/126` `deg1 = 0`, `min/med/max = 8/11/15`; `I_1120: deg1 = 238`), **`deg1 = 0` vanishes past `d = 3` and hurts packing amplification**. Archived as a finite-`d = 3` rigidity curiosity.

## 1. `I_33` Reconfiguration & Stabilizer Audit (`528` Pairs)

| Orbit | `stab` | `deg1` | `deg2` | `1`-swaps | Strict `2→2` (`non-decomp`) | Pairs w/ `2→2` (`nd`) | `2→3` | `|S<1(0.6)|` | `min_h(0.6)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`467`** | **`6`** | `0` | `114` | **`0`** | **`0`** (`0`) | `0` (`0`) | `0` | `132` | `0.57600` |
| **`928`** | `1` | `0` | `128` | **`0`** | **`0`** (`0`) | `0` (`0`) | `0` | `144` | `0.57600` |
| `0` | `1` | `5` | `122` | `5` | `13` (`7`) | `12` (`6`) | `0` | `142` | `0.36000` |
| `503` | `1` | `9` | `111` | `9` | `25` (`18`) | `13` (`9`) | `0` | `137` | `0.21600` |

## 2. Equal-Budget `d = 6` (`3+3`) Product Jamming & LNS Packing (Ref: `1,089`, Record `1,120`)

| Core | `core deg1` (`formula`) | `core deg2` | `|S<1(0.6)|` | `min_h(0.6)` | `s20261223` | `s20261224` | Best (`fd1 / fd2`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `467×467` | `0` (`0`) | `7,524` | `51,744` | `0.33178` | `1,089` (`+0`) | `1,089` (`+0`) | `1,089` (`0 / 7,524`) |
| `928×928` | `0` (`0`) | `8,448` | `53,086` | `0.33178` | `1,089` (`+0`) | `1,089` (`+0`) | `1,089` (`0 / 8,448`) |
| `467×928` | `0` (`0`) | `7,986` | `52,426` | `0.33178` | `1,089` (`+0`) | `1,089` (`+0`) | `1,089` (`0 / 7,986`) |
| `0×0` | `355` (`355`) | `9,272` | `52,000` | `0.12960` | `1,089` (`+0`) | `1,089` (`+0`) | `1,089` (`355 / 9,272`) |
| **`503×503`** | **`675`** (`675`) | `9,324` | `48,131` | `0.04666` | **`1,091` (`+2`, `@510`)** | `1,089` (`+0`) | **`1,091`** (`377 / 7,366`) |

## 3. Next Step

- Remaining Convocation 3 local move: **Move 7c (`S4`, `< 60 s`)** — coordinated half-grid twists `{0, 0.5}^2` on `I_10 × I_10` (`C_5` control `<= 25`).
