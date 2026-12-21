# p5_w18 — Bucket 19: `2^d`-Cube Hole Counting & `(2θ/7)^d` Decay (Pure Lean 4.32.2)

Standalone pure Lean 4.32.2 formalization (core / `Init` only, zero external imports, zero `sorry`, zero warnings, zero custom axioms) of Bucket 19 from `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`.

## Files
- `../staging/Bucket19HoleCounting.lean` — canonical staged Lean module
- `Bucket19HoleCounting.lean` — identical copy inside `p5_w18/`
- `compile_and_axioms.log` — captured Lean 4.32.2 compile & `#print axioms` output
- `script.py` — automated verification script (Lean compile, axiom whitelist, `sorry`/import scan, SHA-256 check, `d=2` witness check, exact `d=1..12` table)
- `output.json` — captured output from `script.py`
- `submission.json` — tournament submission manifest

## Proved (Lean 4.32.2, zero `sorry`, standard axioms only)
All 17 audited theorems depend only on subsets of `{propext, Classical.choice, Quot.sound}` (`finite_d_comparison_tight` depends on zero axioms):
1. `isIndependent_iff_covered_nodup`: `I` (duplicate-free) is independent in `C_7^{⊠ d}` iff the `2^d`-cubes `x + {0,1}^d` are pairwise disjoint in `Z_7^d`.
2. `holes_length_add`, `holes_length_eq`: Exact hole-count identity `|U| + 2^d * |I| = 7^d` (`|U| = 7^d - 2^d * |I|`).
3. `holes_ge_pow7`: 1D line parity implies every line parallel to coordinate 0 has an even number (`2m ≤ 6`) of covered vertices, hence ≥ 1 hole, so `|U| ≥ 7^{D-1}` for every `D ≥ 1`.
4. `cube_packing_bound`, `cube_packing_bound_dim`: `2^D * M ≤ 7^D - 7^{D-1} = 6 * 7^{D-1}`, i.e. `2^{D-1} * M ≤ 3 * 7^{D-1}` (`M ≤ 3 * 3.5^{D-1}`).
5. `holes_ge_9_d2`, `no_size_11_c7_sq`, `alpha_c7_sq_le_10`: At `d = 2`, line parity (`|U| ≥ 7`) plus `|U| = 49 - 4|I| ≡ 1 (mod 4)` forces `|U| ≥ 9`; since `4 * 11 + 9 = 53 > 49`, `α(C_7^{⊠ 2}) ≤ 10`.
6. `witnessC7Sq10_indep`, `witnessC7Sq10_holes`: Verified 10-element independent set in `C_7^{⊠ 2}` with exactly `9` holes (`α(C_7^{⊠ 2}) = 10` is tight). Also `α(C_7) ≤ 3` with verified 3-element witness (`1` hole).
7. `defect_bound_cannot_beat_3_5`: For any rational `p / q < 7 / 2` (`2p < 7q`, `q > 0`), `(p/q)^d < 3 * (7/2)^{d-1}` for all sufficiently large `d`.
8. `constant_defect_cannot_beat_3_5`: Even a constant-fraction hole bound `|U| ≥ (a/b) * 7^d` (`a < b`) cannot beat `7/2 = 3.5` asymptotically.
9. `covered_fraction_decays_to_zero`, `theta_c7_covered_fraction_decays`: For any `θ = p/q < 7/2` (instantiated with `1659/500 = 3.318 > ϑ(C_7)`), `(2θ/7)^d → 0` constructively (exact `Nat` Bernoulli inequality).
10. `finite_d_comparison_tight`, `theta_c7_below_defect_bound_all_ge_3`: Using `33176672/10^7 < ϑ(C_7) < 33176673/10^7`, `3 * 3.5^{d-1}` beats `ϑ(C_7)^d` at `d = 1` (`3 < 3.3177`) and `d = 2` (`10.5 < 11.0069`), and strictly exceeds `ϑ(C_7)^d` for **all** `d ≥ 3` (`36.75 > 36.517` at `d = 3`, `128.625 > 121.153` at `d = 4`).

## Numerical (from `script.py` / `output.json`)
Floating-point `d = 1..12` table for `ϑ(C_7) = 3.3176672073940954`, `(2ϑ/7)^d = (0.947904916398313)^d`, and `1 - (2ϑ/7)^d`.

## Killed
- **Bucket 19 (`2^d`-cube hole counting / parity defect):** Confirmed closed/killed as an asymptotic upper-bound route on `Θ(C_7)`. It is tight at `d = 1, 2` (`α(C_7) = 3`, `α(C_7^2) = 10`), loses to `ϑ(C_7)^d` for all `d ≥ 3`, and converges to `3.5 > ϑ(C_7)` while the covered fraction `(2ϑ/7)^d → 0` exponentially.
