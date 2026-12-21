# lq-p5-w21 — rational_bound_implications (Round 2 clean copy)

**Round-2 update (R2-7 Part A):** clean copy of the Round-1 primary
`lq-p5-w21.lean` into `runs/round2/pod5_lean_round2/agents/lq-p5-w21/`.
Source is unchanged: the Round-1 primary had no `#eval` / diagnostic lines,
`lean_static_scan` reports no forbidden tokens, and imports are Init-only
(`Init`, `Init.Omega`). Fresh Round-2 compile: exit code **0**
(`exit_code.txt`), `compile.log`/`axioms.log` regenerated. Strict v1.1.0
`lean_manifest.json` was regenerated (25 declarations, 25 axiom mappings) and
validated from the campaign root with
`checks/verify_lower_and_quantum.py --manifest ... --rerun-lean --json-out verifier_result.json`:
**ok: true**, status `verified`, 120/120 checks passed, 25/25 declarations
kernel-replayed with matching axioms, axiom union `{propext}` (11 theorems
with `[propext]`, 14 with none), 0 failed checks. Source sha256
`2c2d43b33b1a7ea7de69b3faa02762138754abfd4b917aeb1a6c98bc652e32cd`.
All theorem statements are unchanged from Round 1.

---

# lq-p5-w21 — rational_bound_implications

Pod 5 (lower-bound Lean formalizer), worker `lq-p5-w21`.
Task: self-contained `lq-p5-w21.lean` turning packing / `ThetaGe` facts into
exact decimal rational lower bounds, using only Lean 4.32.2 `Init` (no
Mathlib, no Std, no Lake).

## Status

**proved (Lean)** — compiled with `/opt/homebrew/bin/lean lq-p5-w21.lean`
from this directory, **exit code 0**, no warnings/errors (~1.1 s). All 25
exported theorems are `#print axioms`-checked: 14 depend on no axioms and 11
depend only on `propext` (a subset of the allowed
`{propext, Classical.choice, Quot.sound}`). Zero `sorry`, `admit`, `axiom`,
`unsafe`, `partial`, `native_decide`.

## Files

| file | content |
|---|---|
| `lq-p5-w21.lean` | primary Lean module (all definitions, theorems, `#print axioms`) |
| `compile.log` | exact stdout+stderr of `/opt/homebrew/bin/lean lq-p5-w21.lean` (exit 0) |
| `axioms.log` | all 25 `#print axioms` result lines |
| `verify_constants.py` | exact-integer helper computing/verifying the constants |
| `constants_check.log` | captured output of `verify_constants.py` |
| `submission.json` | machine-readable submission |

## Definitions (canonical vocabulary, WORKER_BRIEF §3)

Copied verbatim into `namespace Pod5`: `p5Cyc`, `TorusPoint`,
`p5TorusConflict`, `p5TorusPacking`, `Z7Point`, `p5Z7Conflict`,
`p5Z7Packing`, and the two canonical lower-bound predicates

```lean
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length
```

## Main theorems

### 1. General implication

```lean
theorem Pod5.p5ThetaGeRat_of_ineq {a b d M : Nat} (hb : 0 < b)
    (hineq : a ^ d ≤ M * b ^ d) (h : ThetaGe M d) : ThetaGeRat a b d
```

Proof: given the `k`-th witness `S` with `S.length = M^k` from `h k`, raise
`a^d ≤ M * b^d` to the `k`-th power. With `Nat.pow_le_pow_left`,
`Nat.mul_pow` and `← Nat.pow_mul` this gives
`a^(d*k) ≤ M^k * b^(d*k) = b^(d*k) * S.length`. (`hb` is kept in the
statement as the denominator positivity condition; the power-arithmetic proof
does not need to divide.)

### 2. Optional comparison wrappers (no reals)

```lean
theorem Pod5.p5ThetaGeRat_mono {a b a' b' d : Nat} (hb : 0 < b) (hb' : 0 < b')
    (hle : a' * b ≤ a * b') (h : ThetaGeRat a b d) : ThetaGeRat a' b' d

theorem Pod5.p5ThetaGeRat_implies_root_gt {a b c e d : Nat} (hb : 0 < b) (he : 0 < e)
    (hlt : c * b < a * e) (h : ThetaGeRat a b d) : ThetaGeRat c e d
```

`p5ThetaGeRat_mono` is the cross-multiplied form of "`a'/b' ≤ a/b` implies the
weaker rational bound", and `p5ThetaGeRat_implies_root_gt` is the strict
version `c/e < a/b` (pure `Nat`, no `ℝ`). `Nat.le_of_mul_le_mul_left` cancels
`b^(d*k) > 0`.

### 3. Seed-record decimal certificates (d = 4..8)

For each seed `(d, M)`, `A_d = floor(1000 * M^(1/d))` is the largest integer
with `A_d^d ≤ M * 1000^d`. Computed by exact integer binary search
(`verify_constants.py`), proved side inequalities by kernel `decide`:

| d | M | `A_d` | side inequality | maximality |
|---:|---:|---:|---|---|
| 4 | 108 | 3223 | `3223^4 = 107904913777441 ≤ 108000000000000 = 108*1000^4` | `108*1000^4 < 3224^4` |
| 5 | 367 | 3257 | `3257^5 = 366512501580908057 ≤ 367000000000000000 = 367*1000^5` | `367*1000^5 < 3258^5` |
| 6 | 1118 | 3221 | `3221^6 = 1116720140583742105321 ≤ 1118000000000000000000 = 1118*1000^6` | `1118*1000^6 < 3222^6` |
| 7 | 3686 | 3232 | `3232^7 = 3683829019348042113875968 ≤ 3686000000000000000000000 = 3686*1000^7` | `3686*1000^7 < 3233^7` |
| 8 | 12143 | 3239 | `3239^8 = 12114000411544634227526162881 ≤ 12143000000000000000000000000 = 12143*1000^8` | `12143*1000^8 < 3240^8` |

Theorems (each proved as `fun h => p5ThetaGeRat_of_ineq (by decide) <ineq> h`):

```lean
theorem Pod5.p5SeedD4_decimal : ThetaGe 108 4 → ThetaGeRat 3223 1000 4
theorem Pod5.p5SeedD5_decimal : ThetaGe 367 5 → ThetaGeRat 3257 1000 5
theorem Pod5.p5SeedD6_decimal : ThetaGe 1118 6 → ThetaGeRat 3221 1000 6
theorem Pod5.p5SeedD7_decimal : ThetaGe 3686 7 → ThetaGeRat 3232 1000 7
theorem Pod5.p5SeedD8_decimal : ThetaGe 12143 8 → ThetaGeRat 3239 1000 8
```

with constants `Pod5.p5A4 = 3223`, `p5A5 = 3257`, `p5A6 = 3221`,
`p5A7 = 3232`, `p5A8 = 3239`; the side inequalities are
`Pod5.p5SeedD4_ineq` … `Pod5.p5SeedD8_ineq` (and the maximality statements
`Pod5.p5SeedD4_strict` … `Pod5.p5SeedD8_strict`).

### 4. d = 5 improvement certificate and 16-digit baseline

`368^(1/5) ≈ 3.259639438693`, hence `A5plus = floor(1000 * 368^(1/5)) = 3259`:

* `3259^5 = 367639191482300299 ≤ 368000000000000000 = 368 * 1000^5`;
* `368 * 1000^5 < 3260^5` (maximality).

```lean
theorem Pod5.p5D5_368_decimal : ThetaGe 368 5 → ThetaGeRat 3259 1000 5
```

Baseline decimal `32588407547461085 / 10^16 = 3.2588407547461085`:

* `32588407547461085^5 = 36754938007497845824321384952606756192627923387199530883004681027339485252502678125
  ≤ 36800000000000000000000000000000000000000000000000000000000000000000000000000000000 = 368*(10^16)^5`;
* it is **strictly weaker** than `3259/1000`:
  `32588407547461085 * 1000 = 32588407547461085000 < 32590000000000000000 = 3259 * 10^16`
  (`Pod5.p5D5_368_beats_baseline`).

```lean
theorem Pod5.p5ThetaGe368_baseline : ThetaGe 368 5 → ThetaGeRat 32588407547461085 (10 ^ 16) 5
theorem Pod5.p5ThetaGe368_baseline_via_mono :
    ThetaGe 368 5 → ThetaGeRat 32588407547461085 (10 ^ 16) 5
```

The second proof derives the baseline from `p5D5_368_decimal` via
`p5ThetaGeRat_implies_root_gt` (no reals, no second `decide`).

## Axioms

`axioms.log` contains the exact output of the 25 `#print axioms` commands at
the bottom of the Lean file:

* `depends on axioms: [propext]` (11): `p5ThetaGeRat_of_ineq`,
  `p5ThetaGeRat_mono`, `p5ThetaGeRat_implies_root_gt`,
  `p5SeedD4_decimal`…`p5SeedD8_decimal`, `p5D5_368_decimal`,
  `p5ThetaGe368_baseline`, `p5ThetaGe368_baseline_via_mono`.
* `does not depend on any axioms` (14): all `*_ineq`, `*_strict` side
  inequalities, `p5D5_368_beats_baseline`.

No `Classical.choice`, no `Quot.sound`, no `Lean.ofReduceBool`.

## Honest scope / falsifier

The module proves conditional implications `ThetaGe M d → ThetaGeRat a b d`
and the exact integer side inequalities. It does **not** construct any packing,
does not prove `ThetaGe` for any of the seed records, and makes no claim that
the certified corridor moves. A counterexample to any theorem would be a
kernel bug or a false arithmetic side inequality; the side inequalities were
independently reproduced in exact Python integers in `constants_check.log`.

## Reproduce

```bash
cd <this directory>
/opt/homebrew/bin/lean lq-p5-w21.lean > compile.log 2>&1; echo $?   # 0
grep -E "depends on axioms|does not depend on any axioms" compile.log > axioms.log
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_constants.py > constants_check.log 2>&1
```
