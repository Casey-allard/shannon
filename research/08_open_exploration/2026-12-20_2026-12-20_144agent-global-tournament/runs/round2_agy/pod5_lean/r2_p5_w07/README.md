# r2_p5_w07 — Exact 10-Row Rational Certificate $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7}) = 7/3$

- **Pod:** `pod5_lean`
- **Status:** `proved (Lean)` + `computer-assisted (exact arithmetic)` (`is_candidate: false`, `gate_passed: false`)
- **Lean module:** [`../staging/HaemersCbar7Exact.lean`](../staging/HaemersCbar7Exact.lean) (standalone pure `Init`-only Lean 4.32.2; zero imports, zero errors, zero warnings, zero `sorry`, zero `admit`, zero `native_decide`)
- **Logs & verifier:** [`compile_axioms.log`](compile_axioms.log), [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json)

## Exact 10-Row Certificate (`p1_sl_w1`)

On $\overline{C_7}$ (`Fin 7`, adjacent iff $(v-u) \bmod 7 \in \{2,3,4,5\}$, non-neighborhood $\overline{N}(u) = \{u-1, u+1 \bmod 7\}$):

| # | Row | Inequality |
|---:|---|---|
| 1 | `A21.2(0, 2)` | $r\{1\} + r\{1,3,6\} - 2r(V) \le -2$ |
| 2 | `A21.2(0, 5)` | $r\{6\} + r\{1,4,6\} - 2r(V) \le -2$ |
| 3 | `A21.2(3, 5)` | $r\{4\} + r\{2,4,6\} - 2r(V) \le -2$ |
| 4 | `submod({1,6}, {2,6})` | $r\{1,2,6\} + r\{6\} - r\{1,6\} - r\{2,6\} \le 0$ |
| 5 | `submod({1,3,6}, {1,4,6})` | $r\{1,3,4,6\} + r\{1,6\} - r\{1,3,6\} - r\{1,4,6\} \le 0$ |
| 6 | `submod({2,4,6}, {2,5,6})` | $r\{2,4,5,6\} + r\{2,6\} - r\{2,4,6\} - r\{2,5,6\} \le 0$ |
| 7 | `mono({1,2}, {1,2,6})` | $r\{1,2\} - r\{1,2,6\} \le 0$ |
| 8 | `mono({3,4}, {1,3,4})` | $r\{3,4\} - r\{1,3,4\} \le 0$ |
| 9 | `mono({1,3,4}, {1,3,4,6})` | $r\{1,3,4\} - r\{1,3,4,6\} \le 0$ |
| 10 | `mono({2,5,6}, {2,4,5,6})` | $r\{2,5,6\} - r\{2,4,5,6\} \le 0$ |

All 10 interior terms cancel identically. The surviving terms are:
- `coeff(V) = -6` (mask `127`)
- Independent-set terms: $+r\{1\} + r\{1,2\} + r\{4\} + r\{3,4\} + 2r\{6\}$ (masks `2, 6, 16, 24, 64`), weighted cardinality sum $= 1 + 2 + 1 + 2 + 2 = 8$
- RHS sum $= -2 - 2 - 2 = -6$
- Result: $-6\,r(V) + 8 \le -6 \implies 14 \le 6\,r(V) \implies 7 \le 3\,r(V) \implies r(V) \ge 7/3$.

## Separation of Evidence

### Proved (Lean 4.32.2, pure `Init`-only, zero `sorryAx`)
- `a21_2_universal`: derives Cycle 21 Theorem A21.2 for all $u, v \in \mathrm{Fin}\ 7$ directly from `SubmodHaemersAxioms` (`nonadj_add` + `mono` + `submod`), with zero extra matrix hypotheses.
- `cert10_exact_rows_match_p1_sl_w1`, `cert10_valid_and_balanced`, `cert10_nonzero_signed_coeffs`: kernel verification (pure `decide`, no `native_decide`) of exact row correspondence, validity, and signed balance `[ (2, 1), (6, 1), (16, 1), (24, 1), (64, 2), (127, -6) ]`.
- `cert_sound` & `cbar7_haemers_cert10_gen`: generic soundness over every `OrdAddCancelCommMonoid` (covering fields, skew fields/division rings, rationals `QRat`, and $\mathrm{II}_1$ von Neumann factor dimensions), plus explicit row-by-row manual proof `cbar7_cert10_manual_ineq` (no `Classical.choice`).
- `cbar7_haemers_cert10_scaled` ($14d \le 6f(V)$), `cbar7_haemers_ge_7_3_scaled` ($7d \le 3f(V)$), `cbar7_cert10_signed_int` ($-6f(V) + 8d \le -6d$), `cbar7_cert10_signed_int_implies`, `cbar7_haemers_unit_ge_3` ($f(V) \ge 3$ for $d=1$), `cbar7_haemers_ge_7_3_Q` ($f(V) \ge 7/3$ over self-contained `QRat`).
- `cbar7_haemers_exact_7_3`: exact tightness via `triangleIncidence` ($d = 3$, 7 rotated triangles $T_i = \{i, i+2, i+4 \bmod 7\}$, `triangleIncidence univ = 7`), matching the $7/3$ lower bound.
- `uniformMatroid2_refutes_weak_axioms`: $U_{2,7}$ (`min(|S|, 2)`) satisfies all weak axioms including $f(I)=|I|$ on every independent set of $\overline{C_7}$ ($\alpha(\overline{C_7}) = 2$), yet $3 f(V) = 6 < 7$; hence `nonadj_add` is strictly necessary.
- `complement_duality_slack_check` ($(7/2)(7/3) = 49/6 > 7$), `seven_thirds_gt_211_100` ($7/3 > 2.11$), `vartheta_cbar7_lt_seven_thirds_of_rho_gt_3_2`, and `minimal_poly_rho_bracket` ($8P(3/2) = -7$, $P(2) = 1$ for $P(x)=x^3-x^2-2x+1$).
- Axiom audit ([`compile_axioms.log`](compile_axioms.log)): only standard Lean axioms (`propext`, `Classical.choice`, `Quot.sound`); zero `sorryAx`.

### Computer-Assisted (Exact Arithmetic, Python 3.15)
- [`script.py`](script.py) / [`output.json`](output.json): independently confirms the 10-row `Fraction` certificate ($\ge 7/3$), constructs the explicit $k=3$ block Haemers matrix $M = B^\top B \in \{0,1\}^{21 \times 21}$ ($M_{vv} = I_3$, $M_{uv} = 0$ on non-edges), and verifies $\operatorname{rk}_{\mathbb{F}}(M[S,:]) = \mathrm{triangleIncidence}(S)$ on all $128/128$ subsets over $\mathbb{Q}, \mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$ ($\operatorname{rk}(M) = 7$).

### Numerical / Killed
- None. (Closes/sharpens the Bucket 16 fractional Haemers value on $\overline{C_7}$ at exact $7/3 > \vartheta(\overline{C_7}) \approx 2.109916$; not a candidate upper bound below $\vartheta(C_7)$.)

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/bin/lean research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/HaemersCbar7Exact.lean
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w07/script.py
```
