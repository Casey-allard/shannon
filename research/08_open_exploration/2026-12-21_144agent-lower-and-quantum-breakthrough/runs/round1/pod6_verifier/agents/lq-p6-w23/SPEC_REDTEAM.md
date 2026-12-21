# Red-team spec / static-analysis checklist for `checks/verify_lower_and_quantum.py`

Author: `lq-p6-w23` (Pod 6 direct worker). Read-only review of the shared verifier;
all adversarial fixtures live under `cases/` in this directory.

## Contract derived from campaign docs

`WITNESS_FORMAT.md`, `TARGETS.md`, `COMMON_BRIEF.md`, `checks/README.md`:

### CLI
- `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --selftest`
  must exit 0, deterministically, and include passing fixtures **and** intentional bad
  witnesses (duplicates, near-conflicts, wrong denominator, non-independent quantum
  gram, bad axiom cases).
- Witness verification CLI is defined by `checks/README.md` (TBD at time of writing).

### Discrete `Z_7^d` (`kind == "discrete_z7"`)
- `d` integer `1..16`; `points` list of `claimed_M` **distinct** integer vectors in `[0,6]^d`.
- Zero-conflict: every pair has a coordinate whose cyclic distance mod 7 is `>= 2`
  (equivalently `max_i cyc_dist(x_i,y_i) >= 2`, i.e. no pair with all cyclic
  distances `<= 1`).
- Must check via two independent methods: (i) exact big-integer bitmask,
  (ii) direct cyclic-coordinate/Chebyshev conflict test.
- Certification compares `M**(1/d)` against the certified baseline via exact
  rational comparison: `Fraction(M) > Fraction("3.2588407547461085") ** d`; no float-only claims.

### Continuous torus (`kind == "continuous_torus"`)
- `points` = exactly `claimed_M` distinct rational vectors of length `d` in `[0, 7/2)^d`.
- Coordinates: exact `fractions.Fraction` only. Accepted spellings per format:
  `"p/q"` or integer string (plain JSON integers also accepted); **never floats**.
- Pairwise cyclic `L_infinity >= 1` exactly:
  `max_i min(|x_i - y_i|, 7/2 - |x_i - y_i|) >= 1`.
- No float in certification path; exact `Fraction` only.

### Records
- Every candidate witness explicit data + runnable verifier/CSV/JSON.
- Verifier must not modify witness files, shared `checks/`, or write outside its
  designated output locations.

## Adversarial vectors covered by `gen_cases.py` (101 cases + 5 IO extras)

1. **Boundary / wrap-around arithmetic**
   - discrete `(0,0),(6,6)` and `(0,0),(6,0)` — naive raw `|dx|` test falsely accepts.
   - discrete `(0,0),(5,5)` — raw `|dx|=5`; cyclic distance 2, must accept.
   - torus `0` vs `3` (raw 3, cyclic 1/2 → reject) and `0` vs `5/2` (cyclic exactly 1 → accept).
   - torus per-coordinate `max` not `min`: `["0","0"],["2","1/2"]` must accept.
2. **Exact-arithmetic boundary (float traps)**
   - `["0", "99999999999999999999/100000000000000000000"]` = 1−1e-20 must **reject**;
     float64 rounds the distance to 1.0 and falsely accepts.
   - `["0","100000000000000000000/100000000000000000000"]` = exactly 1 must accept.
3. **Type discipline**
   - bools (`true`), floats (`1.0`, `0.0`, `0.5`), strings, null, huge ints;
     `bool` is Python `int` subclass — `isinstance(x, int) and not isinstance(x, bool)` required.
   - `d` as bool/float/string/0/17; `claimed_M` as str/negative/mismatch/0.
   - torus decimal/scientific strings (`"0.5"`, `"5e-1"`) → per format reject
     (`Fraction` would accidentally accept); `"nan"`, `"1/0"`, `""`, `"abc"`, `"1/2/3"`.
   - raw non-standard JSON `NaN`/`Infinity` tokens.
4. **Scale / performance**
   - valid d=16 M=1/M=2: a dense `1 << base7_index` bitmask needs 7^16 bits
     (≈4 TB) — must not attempt dense allocation; sparse or per-coordinate encoding required.
   - valid d=8 M=2401, d=6 M=343, d=5 M=49, d=2 M=7 (fast dual-method check).
   - memory capped at 6 GiB + 45 s for `discrete_perf`; 60 s others.
5. **Robustness / no crashes under `-W error`**
   - malformed JSON (truncated/empty/array/null/trailing/non-UTF-8), missing file,
     directory, broken symlink, non-JSON `.txt`.
   - hostile `witness_id` with `../../../../tmp/...`.
   - unexpected top-level metadata fields should be tolerated for valid witness.
6. **Determinism**
   - every case run twice in fresh processes (random hash seed each); normalized
     stdout/stderr/rc compared. `--selftest` run twice.
   - CLI: `--help`, no args, unknown flag.

## Static-analysis checklist (run when the verifier is published)

- [ ] Exact arithmetic: `Fraction` used for every torus distance and bound
      comparison; no `float(...)`, `math.sqrt`, `np.`/`scipy` in the discrete/torus
      certification branches; final bound check uses exact rational inequality
      (note `Fraction("3.2588407547461085") ** 16` is huge but exact).
- [ ] `bool` excluded from integer checks (`isinstance(x, int) and not isinstance(x, bool)`).
- [ ] Duplicate detection independent of conflict check (or conflict check with
      distance 0 also rejects; both fine, but `claimed_M == len(points)` enforced).
- [ ] Discrete d upper bound enforced **before** constructing 7^d structures.
- [ ] Torus coordinate range `0 <= x < 7/2` (strict upper) enforced after exact parse.
- [ ] `Fraction` string parse exceptions (`ValueError`, `ZeroDivisionError`) caught.
- [ ] No `json.load` default acceptance of `NaN`/`Infinity` (use `parse_constant` reject).
- [ ] No use of `abs(x-y)` without cyclic wrap `min(d, 7/2-d)`.
- [ ] Symlink/witness path handling: `resolve()` containment or explicit policy;
      no output path derived unsanitised from `witness_id`.
- [ ] Verifier writes only within its own output location; never mutates witnesses
      or `checks/` inputs; no `__pycache__` (subprocess runs use `-B`).
- [ ] `-W error` clean: no SyntaxWarning/DeprecationWarning/ResourceWarning,
      unclosed file handles closed (`with open(...)`).
- [ ] `--selftest` includes all five mandated bad-fixture classes (duplicate points,
      near-conflicts, wrong denominator, non-independent quantum gram, bad axiom cases).
- [ ] Deterministic output: no set iteration without sorting, no time/random fields
      affecting pass/fail, no hash-order-dependent JSON.

## Harness usage

```bash
cd runs/round1/pod6_verifier/agents/lq-p6-w23
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gen_cases.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error probe_verifier.py
```

Outputs: `probe_results.json`, `probe_summary.md`, `fixture_audit.json`.
