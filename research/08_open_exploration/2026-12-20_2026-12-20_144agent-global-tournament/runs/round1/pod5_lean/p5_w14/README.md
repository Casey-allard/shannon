# p5_w14 — Exact Finite Calibration Codes in Pure Lean 4.32.2

Standalone pure Lean 4.32.2 (`Init` only, zero external imports, zero `sorry`, zero `native_decide`) module:
[`../staging/CalibrationCodes.lean`](../staging/CalibrationCodes.lean).

## What Is Proved (`proved (Lean)`)

1. **Zero-conflict independence, distinctness (`Nodup`), and exact cardinality** via kernel `decide` (bridged to Prop-level strong-product non-conflict over `cycleAdj n a b` via `farApart_iff_not_closedAdj`):
   - `codeC5_1`: $C_5^{\boxtimes 1}$, size **2** (`[0, 2]`), axioms `[propext, Quot.sound]`.
   - `codeC5_2`: $C_5^{\boxtimes 2}$, size **5** (`{(t, 2t mod 5)}`), axioms `[propext, Quot.sound]`.
   - `codeC5_4_kf`: $C_5^{\boxtimes 4}$, size **25** (exact table equal to `codeC5_4_kf_gen` and `scripts/calibration_suite.py:c5_nonlinear_keyed_flat_4d()`), axioms `[propext, Quot.sound]`.
   - `codeC7_1`: $C_7^{\boxtimes 1}$, size **3** (`[0, 2, 4]`), axioms `[propext, Quot.sound]`.
   - `codeC7_2`: $C_7^{\boxtimes 2}$, size **10** (`[(0,0), (0,2), (1,4), (2,0), (2,2), (3,4), (4,1), (4,6), (5,3), (6,5)]`), axioms `[propext, Quot.sound]`.
2. **Non-linearity and non-affinity of `codeC5_4_kf` over $\mathbb{Z}_5^4$** (axioms `[propext, Quot.sound]`):
   - `codeC5_4_kf_not_linear`: $(1,2,1,0) + (1,2,1,0) \equiv (2,4,2,0) \notin C$.
   - `codeC5_4_kf_not_affine`: $(1,2,1,0) + (1,2,1,0) - (0,0,0,0) \equiv (2,4,2,0) \notin C$.
3. **Exact finite optimality upper bounds** (axioms `[propext, Classical.choice, Quot.sound]`):
   - `alpha_C1_le`: $2|L| \le n$ for $n \ge 2$ $\implies$ `alpha_C5_1_le_2`, `alpha_C7_1_le_3`.
   - `alpha_C2_odd_le`: $4|L| \le n(n-1)$ for odd $n \ge 3$ (1-D row parity defect) $\implies$ `alpha_C5_2_le_5`, `alpha_C7_2_le_10`.

## What Is Cross-Checked (Not a New Theorem)

- `script.py` independently parses the exact vertex lists from `../staging/CalibrationCodes.lean`, checks exact vertex-by-vertex equality of `codeC5_4_kf` with `scripts/calibration_suite.py:c5_nonlinear_keyed_flat_4d()`, verifies zero conflicts via `calibration_suite.strong_power` + `verify_independent_set` (all 5 graphs, $n^d \le 625$), re-runs `/opt/homebrew/bin/lean`, and audits all 12 `#print axioms` lines into `output.json` and `compile_axiom.log`.

## What Is Closed / Not Claimed

- **Not a candidate bound (`is_candidate: false`, `gate_passed: false`):** this module certifies finite calibration benchmarks only, not an asymptotic upper bound on $\Theta(C_7)$ or a high-$d$ margin.
- **Bucket 19 confirmation:** `alpha_C2_odd_le` uses the 1-D row parity defect of Bucket 19, which closes exactly at $d=2$ ($\alpha(C_5^2)=5$, $\alpha(C_7^2)=10$) but is asymptotically dead for $d \to \infty$ since $(2\vartheta(C_7)/7)^d \to 0$.
- **$\alpha(C_5^{\boxtimes 4}) \le 25$ is not proved in this file** (the file certifies only the lower bound $\alpha(C_5^{\boxtimes 4}) \ge 25$; the matching upper bound requires $\vartheta(C_5) = \sqrt{5}$).
