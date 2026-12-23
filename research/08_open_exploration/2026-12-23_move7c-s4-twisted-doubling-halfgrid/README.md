# Move 7c — Coordinated Half-Grid `{0, 0.5}^2` & `Z_7^2` Bidirectional Twisted Doubling (`S4`)

| Field | Value |
| :--- | :--- |
| Status | **closed — `OVERALL: PASS | failed=[]` (`7/7` checks); CLEAN PERMANENT `KILL` OF `T1-C3-L` (`max |C_4^{twist}| = 101 <= 102` across `68.72B` exhaustive `{0, 0.5}^2`, `601.6M` exhaustive `2`-valued `Z_7^2`, and SA!)** |
| Date | 2026-12-23 |
| Seam | **`S4`** (Convocation 3 `#3` Move 7c — lower-bound only; final move of Convocation 3 blueprint) |
| Question | Do coordinated half-grid `{0, 0.5}^2` or `Z_7^2` bidirectional twisted-shear doublings `(u + s(v), v + Phi(u))` on `I_10 × I_10` open cavities reaching `104..108` via a recursive rule that transfers to `I_33 × I_33`? |
| Scripts & data | [`move7c_twisted_doubling.py`](move7c_twisted_doubling.py) (`16.47 s`, single-threaded, `< 30 MB` RAM) · [`move7c_results.json`](move7c_results.json) |
| Verifier | [`checks/verify_move7c.py`](checks/verify_move7c.py) — **`OVERALL: PASS | failed=[]`** (`7/7` zero-shared-code checks, direct pairwise + Kronecker `W1(1.0)`). |

## Headline Verdict (Permanent `KILL` of `T1-C3-L`)

Scaling $(\mathbb{R}/3.5\mathbb{Z})^d$ by `2` identifies the half-grid with $\mathbb{Z}_7^d$ (`{0, 0.5}^2` → `{0, 1}^2`, open-cube non-overlap → exact $C_7^{\boxtimes d}$ independence). Via exact 64-bit collision-signature reduction, we searched **68.72 billion** `{0, 1}^2` twists and **601.6 million** `2`-valued $\mathbb{Z}_7^2$ twists **100% exhaustively**, plus `20 × 3,000` SA steps on `{-1, 0, 1}^2` and full $\mathbb{Z}_7^2$:

- **Every single search capped out at `max |C_4^{twist}| = 101 <= 102`** (only `+1` over `I_10 × I_10 = 100`, vs `d = 4` target `108`).
- **Exact `C_5^4` calibration control (`I_5 × I_5`, `255 × 255` exhaustive `{0, 1}^2`):** `1,521` valid nontrivial twists, **`max_raw_cav = 0`, `max_total = 25`**.
- **Per A2's Move 7c rule:** **`T1-C3-L` is permanently `KILLED`.** (Do not run `n = 3 -> 6` transfer.)

## Exact Results Table

| Search Class | Space / Budget | Valid Nontrivial | Max Raw Cavities | Max Total `|C_4^{twist}|` |
|---|---|---:|---:|---:|
| **`C_5^4` control** (`I_5 × I_5`, `{0, 1}^2`) | `65,025` (exhaustive) | `1,521` | **`0`** | **`25`** |
| **`C_7^4` `{0, 1}^2` half-grid** (64-bit sig) | **`68,718,952,449`** (exhaustive, `74,634` sigs) | `222` (`62` sig pairs) | `5` | **`101`** |
| **`C_7^4` `2`-valued `Z_7^2`** (`s=f·a, Phi=g·b`) | **`601,622,784`** (exhaustive; all `800` eval'd) | `800` (`56/2,304` `(a,b)`) | `9` | **`101`** |
| **`C_7^4` SA `{-1, 0, 1}^2`** | `10 × 3,000` steps | `1,500` hits (`E=0`) | `9` | **`101`** |
| **`C_7^4` SA full `Z_7^2`** | `10 × 3,000` steps | `0` hits (`min E=2`) | `0` | `100` |

*(Convocation 3's entire Move 7a/7b/7c + Move 8a queue is now complete. Ready for Convocation 4 or a fresh first-principles pivot.)*
