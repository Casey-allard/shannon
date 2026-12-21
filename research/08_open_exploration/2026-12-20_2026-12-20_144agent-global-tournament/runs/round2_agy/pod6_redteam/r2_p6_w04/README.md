# `r2_p6_w04` — Gate v8 Stress Test: Species 1 `C5`-null & irrational-`|I|`

**Pod:** `pod6_redteam`  
**Gate tested:** `checks/verify_candidate.py` (`GATE_VERSION = "2026-12-20-v8"`, Python 3.15 production path with `skip_ast_check=False`)  
**Run command:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
**Result:** `44/44` adversarial cases matched expected Gate v8 behavior; CLI exit codes `2/2` (`0` for pass, `2` for fail). Full JSON evidence in [`output.json`](output.json).

---

## 1. Exact Arithmetic Results (`computer-assisted (exact arithmetic)`)

### Exact irrationality of $\vartheta(C_7)^d$ in $\mathbb{Q}(\rho)$
Let $\rho = 2\cos(\pi/7)$ with minimal polynomial $\rho^3 - \rho^2 - 2\rho + 1 = 0$ (irreducible over $\mathbb{Q}$ since $\pm 1$ are not roots). Since $(2+\rho)(4 - 3\rho + \rho^2) = 7$, exact `Fraction` arithmetic gives
$$\vartheta(C_7) = -1 + 6\rho - 2\rho^2 \in \mathbb{Z}[\rho].$$
For every $d \in \{1,\dots,7\}$, $\vartheta(C_7)^d$ has nonzero $\rho, \rho^2$ coefficients and 3 distinct Galois conjugates (`all_irrational=True`, `all_degree3=True`), so $|I| = \vartheta(C_7)^d$ is **never an integer**:

| $d$ | $(a, b, c)$ in $a + b\rho + c\rho^2$ | $\vartheta(C_7)^d$ | $\lfloor \vartheta^d \rfloor$ | $\operatorname{dist}(\vartheta^d, \mathbb{Z})$ |
|---:|---|---:|---:|---:|
| 1 | `(-1, 6, -2)` | `3.317667207` | `3` | `0.317667` |
| 2 | `(21, -56, 28)` | `11.006915699` | `11` | `0.006916` |
| 3 | `(-245, 686, -294)` | `36.517283269` | `36` | `0.482717` |
| 4 | `(2793, -7840, 3528)` | `121.152193205` | `121` | `0.152193` |
| 5 | `(-32585, 91238, -40474)` | `401.942658501` | `401` | `0.057341` |
| 6 | `(376957, -1056440, 470596)` | `1333.511977362` | `1333` | `0.488023` |
| 7 | `(-4372221, 12249902, -5450270)` | `4424.148957964` | `4424` | `0.148958` |

### Exact 0-conflict verification of staged record codes & tight $C_5$ controls
Verified via exact disjoint $\{0,1\}^d$-cube packing (`max_mult == 1`, `conflicts == 0`):

| Graph / $d$ | $M$ | Conflicts | `hole_fraction` | `max_fft/M` | `1 - M/vartheta^d` |
|---|---:|---:|---:|---:|---:|
| `C7_d4` (`witness_REPAIRED_d4_108_from107_108v.json`) | `108` | `0` | `0.280300` | `0.682408` | `0.108559` |
| `C7_d5` (`witness_W55555_M367v.json`) | `367` | `0` | `0.301244` | `0.681036` | `0.086934` |
| `C7_d6` (`d6_stage25_1118.txt`) | `1118` | `0` | `0.391818` | `0.643811` | `0.161612` |
| `C7_d7` (`witness_wa_c2_d7_from3686.txt`) | `3686` | `0` | `0.427100` | `0.692482` | `0.166845` |
| `C5_d4` ($I_2^2$) | `25` | `0` | `0.360000` | `1.000000` | `0.000000` |
| `C5_d6` ($I_2^3$) | `125` | `0` | `0.488000` | `1.000000` | `0.000000` |

*(Note: `max_fft/M` is `float64` FFT (`numerical`); cube-disjointness conflict counts are exact.)*

---

## 2. Gate v8 Checks Confirmed Solid (`exact` harness)

- **Positive `c5_control`:** `s1_c5_all_positive`, single-dim `d4`/`d5`/`d6`/`d7` at `1.01e-9`, and `d7=1.0000001e-9` all fail `species1.c5_null_separation`. Exact `1e-9` passes (`val <= STRICT_MARGIN`).
- **Missing / malformed `c5_control`:** Omitted, `null`, missing `d7`, missing `d4` (even though `d4` is advisory in `values`), `False`, `"0.0"`, `[0,0,0,0]`, `NaN`, `Infinity`, and `-Infinity` all fail `species1.c5_control_present` (`10/10`).
- **`is_certified_all_coords`:** Strict Python `is True` rejects `False`, omitted, `1`, `"true"`, and `null` (`5/5`).
- **`assumes_irrational_integer_size`:** Strict Python `is False` rejects `True`, omitted, `0`, `"false"`, and `null` (`5/5`).
- **Honest empirical-only record metrics:**
  - `hole_fraction` on real staged codes (`0.2803..0.4271`) with real tight $C_5$ (`d4=0.36, d6=0.488`) and `is_certified_all_coords=False` fails both `species1.c5_null_separation` and `species1.certified_all_coords`.
  - `max_fft/M` and `1 - M/vartheta^d` (the latter genuinely hits `0.000000` on tight $C_5^4, C_5^6$) fail `species1.certified_all_coords` when honestly flagged `False`.
- **Exact `Fraction` decay threshold & `d4` advisory:** `float(Fraction(3,7)**7 * (1 + Fraction('1e-9')))` fails `species1.beats_local_decay.d7`; `d4=0.0` passes with advisory note only.

---

## 3. Concrete Loopholes & Edge Cases Exposed (for Gate v9)

1. **Self-attestation loophole (empirical-only records):** `s1_empirical_dishonest_bypass` (`max_fft/M` on staged `d4=108..d7=3686`) and `s1_empirical_deficit_dishonest_bypass` (`1 - M/vartheta^d`, where tight $C_5^4, C_5^6$ genuinely equal `0.0`) both **PASS** Gate v8 if the evaluator falsely outputs `is_certified_all_coords: true`. Gate v8 cannot verify that code sweeps all $7^d$ coordinates or genuinely computed `c5_control`.
2. **Self-attestation loophole (irrational `|I|`):** `s1_irrational_size_dishonest_bypass` outputs $\operatorname{dist}(\vartheta(C_7)^d, \mathbb{Z}) \in [0.057341, 0.488023]$ and **PASSES** Gate v8 when `assumes_irrational_integer_size` is falsely set to `false`.
3. **Unbounded negative `c5_control`:** `s1_c5_negative_allowed` (`d4=-1e6, d5=-0.5, d6=-1e-3, d7=-1e-9`) **PASSES** because `species1.c5_null_separation` checks `val <= 1e-9` instead of `abs(val) <= 1e-9` (or `0 <= val <= 1e-9`).
4. **Key-alias shadowing:** `_get_dim_value` returns the first match in `("d4", "d=4", "4", "dimension_4", "d_4")`. `{"d4": 0.0, "d=4": 999.0}` in `c5_control` and `{"d7": 0.5, "d=7": 0.0}` in `values` both **PASS** silently.
5. **AST anti-hardcoding bypasses:** Hardcoded `{"dimension_4": 0.1, ...}` (`s1_ast_bypass_dimension_alias`) and hardcoded `dict(d4=0.1, d5=0.1, d6=0.1, d7=0.1)` with a trivial 1-iter generator (`s1_ast_bypass_dict_kwargs_with_loop`) both **PASS** `code_audit.not_hardcoded_table`. (Bare zero-compute `dict(d4=...)` is caught only by `compute_nodes == 0`.)
6. **AST false positive on literal `c5_control`:** `s1_ast_false_positive_literal_c5` (genuinely computed `values`, literal `c5_control={'d4':0.0,'d5':0.0,'d6':0.0,'d7':0.0}`) **FAILS** `code_audit.not_hardcoded_table` because 4 literal string keys equals the Species 1 threshold `4`.

### Recommended Gate v9 fixes (not applied — read-only audit)
- Reject duplicate/conflicting dimension aliases in `values` and `c5_control`.
- Check `-1e-9 <= val <= 1e-9` (or explicit nonnegativity note) on `c5_control`.
- Extend AST `species_key_set` to include `dimension_4..dimension_7` and `d_4..d_7`, inspect `ast.Call` to `dict(...)` with keyword args, and exclude the `c5_control` dict when checking literal `values` tables (or require independent Pod 6 code audit for all Species 1 `is_certified_all_coords: true` claims).

---

## 4. Candidate / Killed Classification

- **Proposed $\Theta(C_7)$ candidate:** `false` (`pod6_redteam` adversarial verifier harness).
- **No $\Theta(C_7)$ claim or corridor change.** All tests are self-contained inside this directory.
