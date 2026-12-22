# Team `Beta-F1c-Finish-C5-Sw1` — Chunk 9 Report

**Target:** `c5 (1,1,1) sw=1` (`n = 686` orbits of $C_7^3 \boxtimes C_5$ under $\sigma(a,b,c,w) = (b,a,c,(1-w)\bmod 5)$), fiber vector $m = [9,9,24,9,24]$  
**Deliverables:** [script.py](script.py) (`84.89 s`, Python 3.15, exit `0`, zero warnings under `-B -W error`) · [solve_c5_111_sw1_v2.py](solve_c5_111_sw1_v2.py) · [results.json](results.json) (strict RFC 8259, `allow_nan=False`) · `receipts_c5_111_sw1/` (`141` new atomic JSON receipt files: `13` retries + `128` new cases)  
**Read-Only Inputs:** `chunk8/beta_f1c_unconstrained_c5/receipts_c5_111_sw1/` (`26` files untouched) · `chunk6/beta_f1c_k4_exact/script.py`

---

## Executive Verdict: **`PROVED` (100% Exact Closure, `154 / 154` Cases, `0` Timeouts, `0` Feasible)**

**No independent set $I \subset C_7^3 \boxtimes C_5$ invariant under $\sigma(a,b,c,w) = (b,a,c,(1-w)\bmod 5)$ exists with fiber vector $m(I) = [9,9,24,9,24]$.**

- **Cases closed with `0` timeouts:** **`154 / 154`** (`partial_with_TO = 0`, `unrun = 0`)
- **Canonical `split01` masks proved `status = 2`:** **`56,891 / 56,891`** (verified by exact per-`cmask` set equality across all `154` cases)
  - `LP` (`HiGHS` simplex/dual infeasible): **`52,252`**
  - `RHS_ZERO_ROW` (trivial bound violation on zero-free-variable row): **`3,228`**
  - `MILP` (`HiGHS` `status = 2`): **`1,411`**
- **Feasible solutions (`status = 0`):** **`0`**
- **Timeouts:** **`0`**
- **Target `F1c` crossing check (`CLARABEL`, $D(C_5) = \operatorname{TH}(\overline{C_5})$):**
  - $h_D([9,9,24,9,24]) = 34.70450851$, $\mathrm{lhs}(r_0) = 1.0027588$ at $r_0 = 0.3068575838$, $\max r_0 = 0.30657592$ (`th_gauge = 1.000000024`, `certified_in_D = true`).

---

## 1. Key Breakthrough: Three Exact Valid Cut Families (`948 → 1,585` Rows)

Chunk 8's `948`-row formulation suffered `222` timeouts at `tl = 8.0 s` across its first `26` cases (`13` partial cases, dominated by off-diagonal mirror-pair `w3 = 2` cases like `oi00_wm02` [`55` TO] and `oi00_wm04` [`58` TO]).

Adding **`+637` distinct quotient rows** from three exact strong-product odd-cycle/projection inequalities completely collapsed the LP gap:

| Cut Family | Region $\subseteq V(C_7^3 \boxtimes C_5)$ | Valid RHS | Quotient Rows | Proof |
|---|---|---:|---:|---|
| `c5cube` | $(2 \times 2 \times 2) \times C_5$ | `2` | `196` | $\alpha(C_5) = 2$ (beats clique sum `2.5`) |
| `c7k2` | $(2 \times 2 \times 7) \times K_2$ (3 axis orientations) | `3` | `364` | $\alpha(C_7) = 3$ (beats clique sum `3.5`) |
| `c7c5` | $(2 \times 2 \times 7) \times C_5$ (3 axis orientations) | `7` | `77` | $\alpha(C_7 \boxtimes C_5) = 7$ (beats `8.75`) |

Full formulation (`n = 686` orbits, `n_rows_total = 1,585`):
- `892` base Chunk 6 rows (`2×2×2×K_2 <= 1`, `2×7×7×K_2 <= 10`, `7×7×7×K_2 <= 33`)
- `14` `c5_2x7x7` rows (`2×7×7×C_5 <= 23`)
- `42` `t_lower_bounds` rows (`t(ax, i), u(ax, i) >= 3` from $m_2+m_3 = m_1+m_2 = 33 = \alpha(C_7^3)$)
- `637` new Chunk 9 rows (`196` `c5cube` + `364` `c7k2` + `77` `c7c5`)

### Independent Verification (Executed in `script.py`)
1. **Direct `HiGHS` MILP proofs of cut independence numbers:** `alpha_C5 = 2`, `alpha_C7 = 3`, `alpha_C7_x_C5 = 7`, `alpha_C7_2 = 10`, `alpha_C7_2_x_C5 = 23` (and `alpha(C_7^3) = 33` cited from Baumert et al. 1971 / prior repository stages).
2. **Known `c5 (1,1,1) sw=1` witness cross-check:** Chunk 6's `0`-edge witness $m = [2,2,31,2,31]$ (`|I| = 68`, satisfying $m_2+m_3 = m_1+m_2 = 33$) has **`min_slack = 0.0`** across **all `1,585` rows**, with **`920 / 1,585` rows tight** (`0` violations).
3. **Impact on Chunk 8's `222` timeouts:** **`220 / 222` died at the LP root** and the remaining **`2`** (`oi=00, wm=04`, `cmask ∈ {117, 409}`) died in `0.40 s` and `0.47 s` of `HiGHS` MILP (`0` TO; total `29.53 s` single-core benchmark).

---

## 2. Dynamic Receipt Aggregation (Chunk 8 Read-Only + Chunk 9)

| Source | Cases / Role | `LP` | `RHS_ZERO_ROW` | `MILP` | `TO` | `FEAS` |
|---|---|---:|---:|---:|---:|---:|
| `chunk8` *(read-only)* | `13` closed + `13` partial | `5,784` | `436` | `1,388` | `222` *(superseded by retry)* | `0` |
| `chunk9_retry` | Retried all `222` Chunk 8 TO masks | `220` | `0` | `2` | `0` | `0` |
| `chunk9_new` | All `128` remaining `(oi, wmask)` cases (`49,061` masks) | `46,248` | `2,792` | `21` | `0` | `0` |
| **Deduped Total** | **`154 / 154` cases (`56,891 / 56,891` masks)** | **`52,252`** | **`3,228`** | **`1,411`** | **`0`** | **`0`** |

- Wall time for `solve_c5_111_sw1_v2.py 30.0 7` (`141` jobs): **`1,377.0 s`** (`~23 min` on 7 workers; only **`23` MILPs** needed across all `49,283` new/retry masks!).
- Re-verification in `script.py`: **`84.89 s`**, exit `0`, zero warnings under `-B -W error`.
- Exact `|w3|` distribution across the `154` cases: `{0: 36, 1: 51, 2: 34, 3: 21, 4: 8, 5: 3, 6: 1}`.

---

## 3. Remaining Open Scope Outside This Task

This closes **`c5 (1,1,1) sw=1`** (`n = 686`) completely for $m = [9,9,24,9,24]$. The other `C_7^3 ⊠ C_5` $Z_2$ quotients (`c5 (1,-1,-1)`, `c5 (1,1,-1) sw=1`, `c5 (-1,-1,-1)`) and unconstrained `C_7^3 ⊠ Cbar_7` (`|I| >= 73`) were outside Team `Beta-F1c-Finish-C5-Sw1`'s scope. The same three valid cut families (`c5cube`, `c7k2`, `c7c5`) apply verbatim to all remaining `C_7^3 ⊠ C_5` quotients.
