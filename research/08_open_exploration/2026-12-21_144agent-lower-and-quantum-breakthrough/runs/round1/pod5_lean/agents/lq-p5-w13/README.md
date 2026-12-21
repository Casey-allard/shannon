# lq-p5-w13 — exact integer threshold table (`thresholds`)

**Agent:** `lq-p5-w13` (Pod 5, pure Lean 4.32.2 lower-bound formalizer)
**Directory:** `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod5_lean/agents/lq-p5-w13/`
**Status:** `proved (Lean)` — compiled, exit code 0, zero `sorry`/`admit`/`axiom`/`native_decide`, all exported theorems depend on **no axioms**.

## Task

Kernel-certify the exact integer threshold table of `TARGETS.md` for the certified
baseline

```
B = 32588407547461085 / 10^16 = 3.2588407547461085.
```

For each `d = 5..16`, `M_d` is the minimal integer with `M_d > B^d`, i.e. the
minimal packing size that would beat the certified lower bound in dimension `d`:

| d | M_d |
|---:|---:|
| 5 | 368 |
| 6 | 1,198 |
| 7 | 3,904 |
| 8 | 12,721 |
| 9 | 41,455 |
| 10 | 135,093 |
| 11 | 440,246 |
| 12 | 1,434,689 |
| 13 | 4,675,422 |
| 14 | 15,236,456 |
| 15 | 49,653,182 |
| 16 | 161,811,813 |

## Exact integer formulation (and erratum in the task message)

Since `B^d = 32588407547461085^d / 10^(16*d)`, the threshold statement
`M_d - 1 < B^d < M_d` is equivalent, in exact `Nat` arithmetic, to

```
lower_d :  (M_d - 1) * 10^(16*d) < 32588407547461085^d   (M_d - 1 does NOT beat the baseline)
upper_d :  32588407547461085^d < M_d * 10^(16*d)         (M_d DOES beat the baseline)
```

**Erratum (verified with exact Python).** The task message displayed the
inequalities with an extra `^d` on `M_d`:

```
(M_d - 1)^d * 10^(16*d) < 32588407547461085^d      -- FALSE for every d >= 5
32588407547461085^d < M_d^d * 10^(16*d)            -- true but only B < M_d
```

Those reduce to `M_d - 1 < B` (false: e.g. `367 > 3.2588...`) and `B < M_d`
(trivially true: `3.2588... < 368`); they are not the threshold statement.
Likewise the task's `112^4 * 10^64 < 32588407547461085^4` is false. The correct
d=4 non-improvement is `112 * 10^64 < 32588407547461085^4` (i.e. `112 < B^4`,
with `B^4 = 112.785...`). Per the instruction "include only exactly true
statements you verify", the true un-exponentiated statements are formalized
below, and the false literal forms are *refuted* as Lean diagnostics.

## What compiled

Single file `lq-p5-w13.lean` (`import Init` only, no Mathlib/Std/Lake).
All proofs are closed `Nat` inequalities discharged by the kernel type-checker
via `by decide` (`Init` only; no `native_decide`). All `#print axioms` lines are
at the bottom of the file.

### Threshold theorems (24 + conjunction)

For each `d ∈ {5,…,16}`:

* `p5Threshold_d{d}_lower : (M_d - 1) * 10 ^ (16 * d) < 32588407547461085 ^ d`
* `p5Threshold_d{d}_upper : 32588407547461085 ^ d < M_d * 10 ^ (16 * d)`

and `p5Threshold_table` is the conjunction of all 24 facts (lower/upper per `d`,
right-associated `∧`), proved by `exact ⟨…⟩` from the 24 lemmas.

### d = 4 facts

* `p5Threshold_d4_lower : (113 - 1) * 10 ^ (16 * 4) < 32588407547461085 ^ 4`
  (i.e. `112 * 10^64 < Bnum^4`; 112 does not beat the baseline)
* `p5Threshold_d4_upper : 32588407547461085 ^ 4 < 113 * 10 ^ (16 * 4)`
  (113 would be the minimal threshold)
* `p5Threshold_d4_noImprove : 112 * 10 ^ 64 < 32588407547461085 ^ 4`
* `p5Threshold_d4_seed108 : 108 * 10 ^ 64 < 32588407547461085 ^ 4` (the 108 seed also fails)
* `p5Threshold_d4_facts` — conjunction of the three d=4 facts above

### Diagnostics (erratum witnesses, exactly proved negations)

* `p5Threshold_literal_d5_lower_refuted : ¬ ((368 - 1) ^ 5 * 10 ^ (16 * 5) < 32588407547461085 ^ 5)`
* `p5Threshold_literal_d4_refuted : ¬ (112 ^ 4 * 10 ^ 64 < 32588407547461085 ^ 4)`

## Proof idea / independence

Each inequality is a closed ground `Nat` expression. `by decide` asks the kernel
to reduce the decidable `Nat.lt` proposition; Lean's kernel evaluates the
arbitrary-precision `Nat` arithmetic and checks the result, producing a proof
term with **no axioms** (unlike `native_decide`, which is not used). There are no
definitions with assumptions and no non-core imports.

## Verification evidence

### Python pre-check

`verify_thresholds.py` (run with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`)
→ exit code 0, `ALL_TRUE = True`; exact output including 80-digit decimal
cross-checks is in `verify_thresholds.log`.

| d | M_d | lower true | upper true | gap digits |
|---:|---:|:---:|:---:|---:|
| 5 | 368 | ✓ | ✓ | 80 |
| 6 | 1,198 | ✓ | ✓ | 96 |
| 7 | 3,904 | ✓ | ✓ | 112 |
| 8 | 12,721 | ✓ | ✓ | 128 |
| 9 | 41,455 | ✓ | ✓ | 144 |
| 10 | 135,093 | ✓ | ✓ | 160 |
| 11 | 440,246 | ✓ | ✓ | 176 |
| 12 | 1,434,689 | ✓ | ✓ | 192 |
| 13 | 4,675,422 | ✓ | ✓ | 208 |
| 14 | 15,236,456 | ✓ | ✓ | 224 |
| 15 | 49,653,182 | ✓ | ✓ | 240 |
| 16 | 161,811,813 | ✓ | ✓ | 256 |

The margins are at least ~10^80 in integer terms, so there is no numerical
fragility; the kernel `decide` checks the exact big integers.

### Lean compilation

Command (from this agent directory):

```
/opt/homebrew/bin/lean lq-p5-w13.lean > compile.log 2>&1
```

* **Exit code:** `0`
* **Compile time (last saved run, bash `time`): real 16.401 s, user 4.340 s, sys 0.228 s**
  (an earlier identical run measured real 20.279 s / user 4.663 s; wall time
  varied with machine load, user CPU time ≈ 4.3–4.7 s)
* `compile.log`: 32 lines, all `#print axioms` output, no warnings/errors
* `axioms.log`: the 32 exact axiom-audit lines; every exported theorem reports
  `does not depend on any axioms`
* Static scan of `lq-p5-w13.lean`: no `sorry`, `admit`, `native_decide`,
  `unsafe`, `partial`, or `axiom` declaration (only the required `#print axioms`
  audit lines and the "Axiom audit" comment). Only `import Init`.

### Axioms per theorem

All 32 exported theorems: **`[]`** (no axioms). Exact lines, one per theorem:

```
'p5Threshold_d5_lower' does not depend on any axioms
'p5Threshold_d5_upper' does not depend on any axioms
'p5Threshold_d6_lower' does not depend on any axioms
'p5Threshold_d6_upper' does not depend on any axioms
'p5Threshold_d7_lower' does not depend on any axioms
'p5Threshold_d7_upper' does not depend on any axioms
'p5Threshold_d8_lower' does not depend on any axioms
'p5Threshold_d8_upper' does not depend on any axioms
'p5Threshold_d9_lower' does not depend on any axioms
'p5Threshold_d9_upper' does not depend on any axioms
'p5Threshold_d10_lower' does not depend on any axioms
'p5Threshold_d10_upper' does not depend on any axioms
'p5Threshold_d11_lower' does not depend on any axioms
'p5Threshold_d11_upper' does not depend on any axioms
'p5Threshold_d12_lower' does not depend on any axioms
'p5Threshold_d12_upper' does not depend on any axioms
'p5Threshold_d13_lower' does not depend on any axioms
'p5Threshold_d13_upper' does not depend on any axioms
'p5Threshold_d14_lower' does not depend on any axioms
'p5Threshold_d14_upper' does not depend on any axioms
'p5Threshold_d15_lower' does not depend on any axioms
'p5Threshold_d15_upper' does not depend on any axioms
'p5Threshold_d16_lower' does not depend on any axioms
'p5Threshold_d16_upper' does not depend on any axioms
'p5Threshold_table' does not depend on any axioms
'p5Threshold_d4_lower' does not depend on any axioms
'p5Threshold_d4_upper' does not depend on any axioms
'p5Threshold_d4_noImprove' does not depend on any axioms
'p5Threshold_d4_seed108' does not depend on any axioms
'p5Threshold_d4_facts' does not depend on any axioms
'p5Threshold_literal_d5_lower_refuted' does not depend on any axioms
'p5Threshold_literal_d4_refuted' does not depend on any axioms
```

## Files

| file | purpose |
|---|---|
| `lq-p5-w13.lean` | primary deliverable: 32 exported theorems, 235 lines |
| `compile.log` | exact Lean stdout+stderr (32 `#print axioms` lines) |
| `axioms.log` | extracted `#print axioms` lines |
| `time.log` | bash `time` output of the final compile |
| `verify_thresholds.py` | exact Python integer check + 80-digit decimal cross-check |
| `verify_thresholds.log` | captured output of `verify_thresholds.py` |
| `gen_lean.py` | deterministic generator of `lq-p5-w13.lean` from the table |
| `submission.json` | machine-readable manifest |
| `README.md` | this file |

## Honest scope

The Lean file certifies the exact integer arithmetic of the threshold table only:
given the certified rational baseline `B`, it proves which integers `M` exceed
`B^d` for `d = 5..16` (and the `d = 4` non-improvement facts). It does not itself
prove the existence of any packing or any theorem about `Θ(C7)`; the baseline is
taken as the campaign's certified input. No blockers remain for this task. The
only discrepancy found was the extra `^d` on `M_d` in the task message's displayed
inequalities (and on `112` in the d=4 line), which makes the displayed lower
inequality false; the mathematically correct threshold inequalities were proved
and the false literal forms are refuted as diagnostics.
