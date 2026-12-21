# `r2_p4_w25` — Independent Verification of `T4-SHEARER-TC-1118` (`k`-Body Shearer Blindness on `U = X - V mod 7`)

## Summary

Independent dual-method verification of uniform `k`-body Shearer (Han's inequality) on the cube-injection $U = X - V \pmod 7$ ($X \sim \mathrm{Unif}(I)$, $V \sim \mathrm{Unif}(\{0,1\}^d)$) across all staged `d=4..7` records (plus `d=8, M=12143` bonus cross-check) and tight $C_5 \mathbin{@} \sqrt{5}$ controls.

**Key finding (exact threshold audit):**
1. **Blindness vs. $\vartheta(C_7) = 3.317667207394096$ holds unconditionally:** every uniform `k`-body Shearer ceiling `2^(Hbar_k(U)/k - 1)` for every `k < d` across all 6 `d=4..7` records (and `d=8, M=12143`) is strictly above $\vartheta(C_7)$. The global minimum for `d=4..7, k < d` is **`3.338175`** (`d7_3670, k=6`, margin **`+0.020507`**), and for `d=8, M=12143` is **`3.349542`** (`k=7`, margin **`+0.031875`**).
2. **Literal `>= 3.419` discrepancy flagged:** the literal bound `>= 3.419` **holds** for all `k < d` on `d4_108` (min `3.453613`), `d5_367` (min `3.457481`), and `d6_1118` (min **`3.419933`**), and for `k <= 5` on `d7_3686` (min **`3.419068`**). However, it **fails literally** at:
   - `d6_1109, k=5`: **`3.417920`** (`-0.001080` below `3.419`, `+0.100253` above $\vartheta(C_7)$)
   - `d7_3670, k=5`: **`3.401761`** (`-0.017239` below `3.419`, `+0.084094` above $\vartheta(C_7)$)
   - `d7_3670, k=6`: **`3.338175`** (`-0.080825` below `3.419`, `+0.020507` above $\vartheta(C_7)$)
   - `d7_3686, k=6`: **`3.360124`** (`-0.058876` below `3.419`, `+0.042457` above $\vartheta(C_7)$)
   - Bonus `d8_12143`: `k=6` = **`3.413868`** (`-0.005132`), `k=7` = **`3.349542`** (`-0.069458`).

Thus the brief's `3.419` figure matches `d6_1118` (`k=5`: `3.419933`) and `d7_3686` (`k <= 5`: `3.419068`), not `k = d - 1` across all `d=4..7` records; the qualitative exclusion that uniform `k`-body Shearer on `U = X - V (mod 7)` fails to beat $\vartheta(C_7)$ for all `k < d` is fully confirmed.

## Separation of Evidence

### Proved (written)
- For any independent set $I \subseteq \mathbb{Z}_7^d$ of $C_7^{\boxtimes d}$, $(X, V) \mapsto U = X - V \pmod 7$ is injective on $I \times \{0,1\}^d$, giving $H(U) = \log_2|I| + d$.
- By uniform `k`-body Shearer (Han's inequality), $H(U) \le \frac{d}{k}\bar{H}_k(U)$, hence $|I|^{1/d} \le 2^{\bar{H}_k(U)/k - 1}$.
- Beating $\vartheta(C_7)$ requires average KL deficit $\log_2 7 - \bar{H}_k(U)/k > \log_2(7 / (2\vartheta(C_7))) = \log_2(\vartheta(\overline{C_7})/2) = 0.0771857441$ bits/coord.

### Exact (verified in `script.py`)
- All 7 staged records (`d4_108`, `d5_367`, `d6_1109`, `d6_1118`, `d7_3670`, `d7_3686`, `d8_12143`) and both $C_5$ controls (`C5_sq_M5`, `C5_4_M25`) pass exact `0`-conflict cube-injection checks: $|I - \{0,1\}^d| = M \cdot 2^d$.
- Dual-method entropy check (separable 1D shift-average vs. direct $2^k$-shift enumeration) agrees to **`7.105e-15` bits** max difference.

### Numerical (`output.json`)
| Record | `d` | `M` | Rate | Min Shearer (`k < d`) | `k` | `>= 3.419` (all `k < d`) | Margin vs $\vartheta(C_7)$ | `k=5` Shearer | `k=d-1` Shearer | `k=d-1` Markov-SSA |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| `d4_108` | 4 | 108 | 3.223710 | 3.453613 | 3 | yes | +0.135946 | — | 3.453613 | 3.432757 |
| `d5_367` | 5 | 367 | 3.257866 | 3.457481 | 4 | yes | +0.139814 | — | 3.457481 | 3.435261 |
| `d6_1109` | 6 | 1109 | 3.217278 | 3.417920 | 5 | **no** (-0.001080) | +0.100253 | 3.417920 | 3.417920 | 3.379939 |
| `d6_1118` | 6 | 1118 | 3.221615 | 3.419933 | 5 | yes | +0.102266 | 3.419933 | 3.419933 | 3.381357 |
| `d7_3670` | 7 | 3670 | 3.230264 | 3.338175 | 6 | **no** (-0.080825) | +0.020507 | 3.401761 | 3.338175 | 3.293485 |
| `d7_3686` | 7 | 3686 | 3.232272 | 3.360124 | 6 | **no** (-0.058876) | +0.042457 | 3.419068 | 3.360124 | 3.318645 |
| `d8_12143` | 8 | 12143 | 3.239968 | 3.349542 | 7 | **no** (-0.069458) | +0.031875 | 3.451080 | 3.349542 | 3.302093 |

**Tight `C_5 @ sqrt(5)` controls (rate `2.236068`):**
- `C5_sq_M5`: `k=1 -> 2.500000` (blind; `k=2` exact `2.236068`).
- `C5_4_M25`: `k=1 -> 2.500000`, `k=2 -> 2.408731`, `k=3 -> 2.320794` (all blind; `k=4` exact `2.236068`).

### Killed / Diagnostic Notes
- **Non-uniform fractional Shearer LP** (`frac_shearer_lp_ceil` in `output.json`) drops to `3.231132` on `d7_3670` (`k=5,6`) and `3.316573` on `d7_3686` (`k=5,6`) only by exploiting planted near-product splits (`d5_367 x C_7^2`, mutual information `0.0027` bits on `d7_3670`, `0.2600` bits on `d7_3686`), not a universal symmetric upper bound.
- **Symmetric Markov / strong-subadditivity ceiling** `2^((Hbar_k + (d-k)(Hbar_k - Hbar_{k-1}))/d - 1)` dips below $\vartheta(C_7)$ only at `k = d - 1` on `d7_3670` (`3.293485`) and `d8_12143` (`3.302093`), while fixed-`k` values drift back up with `d` (e.g. `k=5`: `3.381357` at `d=6, M=1118` -> `3.385690` at `d=7, M=3686` -> `3.418698` at `d=8, M=12143`).
- Full tables for every `(record, k)` including `support_ceil`, `renyi2_ceil`, `TC_k_bits`, `Hmin`/`Hmax`, and active fractional-LP covers are in `output.json`.

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w25/script.py
```
