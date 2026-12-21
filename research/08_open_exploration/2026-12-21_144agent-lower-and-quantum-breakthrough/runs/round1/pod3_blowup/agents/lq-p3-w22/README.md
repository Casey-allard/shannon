# lq-p3-w22 — Pod-3 internal exact verifier and red-team harness

Agent: `lq-p3-w22` (Pod 3 / `pod3_blowup`). Timeline tree `tree-cf3b9aaf4be9b9c1`, task `task-24`.
All writes are inside `runs/round1/pod3_blowup/agents/lq-p3-w22/`. No subagents, no git, no installs, no protected paths.

## Deliverables on disk

| file | contents |
|---|---|
| `pod3_verify.py` | pure-stdlib deterministic exact verifier (final sha256 `ac5663e42b716eb63dfefd3f3d6655d6c6672efb5c2c8f5c8a078f6e8a1cc98a`) |
| `selftest_output.txt` | selftest log + JSON: **41/41 PASS, 0 FAIL** on final verifier |
| `seed_verification.json` | all 5 read-only seeds verified: **5/5 valid, 0 invalid** |
| `crosscheck.json` | product-lift / torus / compact-generator cross-check: **4/4 valid** (see caveat on verifier revision below) |
| `crosscheck/` | materialised d=8 `108^2` lift (11664 pts), d=9 `108*367` lift (39636 pts), exact rational torus d=5 M=243 grid, d4 factor JSON, compact product generator JSON |
| `README.md`, `submission.json` | this report and machine-readable submission |

## Exact conventions and algorithms

**Discrete `discrete_z7` (`d` 1..16, integer points in `[0,6]^d`, `claimed_M == len(points)`, distinct).**
Zero-conflict follows `WITNESS_FORMAT.md`: every two distinct points satisfy
`max_i cyc_dist_7(x_i,y_i) >= 2` (no pair has cyclic Chebyshev distance <= 1).
Closed radius-1 neighborhoods of two valid codewords MAY overlap (e.g. distance exactly 2); per the
lead's pitfall note, method A marks the **codeword-center bitset** and tests the offset box.

- **Method A (exact offset-box marking on ambient center bitset):** encode points in `Z_7^d` as bits
  of one big integer `S` (bit index `sum_i x_i 7^i`). Let `B = {-1,0,1}^d`. Compute
  `A = union_{delta in B minus {0}} (S + delta)` coordinate by coordinate with cyclic big-integer
  shifts (`A <- A | sh+(A) | sh-(A) | sh+(S) | sh-(S)`). Conflict iff `A & S != 0`; also
  `popcount(S) == M` checks distinctness. For `d > 10`, the same recurrence is run on Python sets
  (fallback, exact). Not a neighborhood-disjointness test.
- **Method B (independent exact pairwise cyclic-Chebyshev bitset):** for each coordinate `i` and
  value `v`, `B[i][v]` is a bitset over point indices. For each point and radius `t`, intersect
  `OR_{delta=-t..t} B[i][(x_i+delta) mod 7]` over `i`; cumulative counts give the exact pair-distance
  histogram for distances 0..3, and `pairs <= 1` is the conflict count (examples recorded). A literal
  `O(M^2 d)` pairwise loop is used in selftests to cross-check the histogram on a tiny fixture.
- Methods A and B must agree (`methods_agree`); both must be zero-conflict and distinct for validity.
- Baseline: exact integer comparison `M * 10^(16d) > 32588407547461085^d`; exact 30-digit root
  interval via integer `d`-th roots (no floats in the claim). Baseline is `32588407547461085/10^16`.

**Continuous torus `continuous_torus`.** Coordinates must be JSON strings matching `p` or `p/q`
(sign allowed, denominator positive); JSON floats/ints are rejected. `Fraction` parsing only,
`0 <= x < 7/2`, exact distinctness, and exact cyclic `L_infinity >= 1` on `R/(7/2)Z`.
For `M <= 300` a literal `Fraction` pairwise loop certifies and reports the exact minimum.
For larger `M` the same exact `Fraction` coordinates are converted exactly to a common-denominator
integer model (`D = lcm` of denominators and 2, period `P = 7D/2`, coordinate `a = x*D`);
conflict means scaled cyclic distance `< D` in every coordinate. Exact bitset bin windows (`7` bins,
width `D/2`, radius 2 or 1 for width 1) generate a rigorous candidate superset, then each candidate
pair is checked with exact integer cyclic distances (no float/numpy anywhere). Valid witnesses with
`M > 300` report `min_pairwise_cyclic_linf` as `null` with certified lower bound `1` (the candidate
superset contains every pair with distance `< 1`); conflicts are counted and examples reported.

**Compact generator.** Supported product/concat schema (`representation == "compact_generator"`):
factors may be `path/file/witness_path/seed_file` (inside pod3 `agents/` or read-only `seeds/`) or
inline `kind+points`; factor hashes (`sha256/hash/file_sha256/witness_sha256/seed_sha256`) are
checked against actual file bytes; each factor is fully verified as a materialised witness (or
recursively as a compact generator) with a shared factor cache; metadata `d/M/witness_id` are
compared; total `d = sum factor d`, total `M = product factor M` must equal declared values.
Accepted product types include `direct_product`, `cartesian_product`, `cartesian_concatenation`,
`lexicographic_cartesian_concatenation` (w18 expansion object) and variants; twisted/glued/Polak
types are explicitly marked **unsupported/not certified**. For product types the block lemma is an
exact proof of pairwise independence of all concatenations from verified factor independence. When
`total M <= 250000` (threshold argument `--stream-threshold`), a deterministic full stream is
generated, counted and SHA-256 hashed; above that the block lemma remains exact and streaming is
reported as skipped. `d > 16` compact generators are verified mathematically and flagged
`schema_d_1_16: false` (not rejected), whereas materialised discrete witnesses enforce `d in 1..16`.

## Results

### Selftests (final verifier `ac5663…`)
`SUMMARY total=41 passed=41 failed=0 all_passed=True`.
Included: all 5 seeds passing; valid tiny discrete fixtures including boundary distance exactly 2
and distance-5-mod-7 (non-conflict); invalid duplicate point; near-conflict at difference 6 mod 7 in
one coordinate (`pair at distance 1 = 1`); conflicts; coordinates 7 and 8 out of range; negative
coordinate; `claimed_M` mismatch; non-integer coordinates (float/string/bool); wrong length; wrong
kind; torus floats and JSON ints rejected; bad rational string `1.5`; zero denominator `1/0`;
`99/100` conflict; exact `7/8` conflict with exact min Linf reported; coordinate `7/2` out of range;
negative torus coordinate; duplicate torus point; torus claimed_M mismatch; exact boundary Linf=1
passing; compact generator valid product with stream count/hash, hash-mismatch, total-M mismatch and
twisted-type unsupported cases. Command:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pod3_verify.py --selftest
```

### Seeds (`seed_verification.json`)
5/5 valid, 0 invalid; each has min cyclic Chebyshev distance 2 and 0 pairs at distance 0 or 1.
Exact seed SHA-256 prefixes: d4 `fe438f33338f2401…` M=108; d5 `d10f43a2b03eb020…` M=367;
d6 `44dc88356a469f9d…` M=1118; d7 `a03c223141d149a9…` M=3686;
d8 `79e5decb5fe82755…` M=12143. None beats the certified baseline (`beats_baseline: false` for all).
Pair histograms: d4 `{2:1512, 3:4266}`, d5 `{2:12546, 3:54615}`, d6 `{2:84496, 3:539907}`,
d7 `{2:684636, 3:6106819}`, d8 `{2:5235741, 3:68484412}`; zero pairs at distance 0/1.

### Lift / torus cross-checks (`crosscheck.json`)
All 4 entries valid, none baseline-beating:
- materialised `108 x 108` product, d=8 M=11664 (file sha256 prefix `c4ceccee898b9d4e…`),
  both methods agree, min distance 2; timings method A 13.92 s, method B 4.47 s (under load).
- materialised `108 x 367` product, d=9 M=39636 (file sha256 prefix `d8b4f04dc9a0212b…`),
  both methods agree, min distance 2; timings method A 301.10 s, method B 49.84 s (wall-clock,
  heavily contended host). Exact root interval lower `3.242640994279939929068994148835`.
  Product identity: 108^2=11664, 108*367=39636; root 11664^(1/8)=3.2237098…,
  39636^(1/9)=3.24264099…, both below baseline.
- exact rational torus grid `{0,1,2}^5`, d=5 M=243, min cyclic Linf exactly `1`, valid.
- compact product generator d=8 M=11664 (factors = our d4 M=108 factor JSON, hashes checked);
  valid, full stream verifies 11664 points and SHA-256 hash.

**Caveat:** `crosscheck.json` was produced by verifier revision `5912cf845f9e07df…`, before the
final `ac5663…` patch that added `generator_id` alias, shared cache, seeds-file generator support and
the fast exact scaled-integer torus path. The certified results remain the same inputs/fixtures;
`pod3_verify.py --crosscheck` can be rerun to regenerate under the final hash.

### Pod-3 agents scan status (hard sync interrupted)
The full `pod3_verify.py --scan` walk was started against the rapidly growing pod3 agents tree but
was stopped at the hard-sync wrap-up before writing `verification_report.json`. At the snapshot
there were ~120 JSON files (later ~272 as other workers resumed/finalized), including w02/w18
materialised discrete witnesses and w02/w18 compact product generators. The verifier handles:
materialised `discrete_z7` (both methods), `continuous_torus` (exact Fraction / fast scaled path,
including w04's d5 M367 denominator-14 and d8 M12143 half-integer-grid witnesses), and w02/w18
compact generators (`cartesian_concatenation`, w18 `expansion` lexicographic concatenation with
factor `sha256`/`path` and `seeds/seed_sha256` factors). No baseline-beating witness was found in
anything verified here (seeds/crosschecks all below baseline). **Lead action:** rerun

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pod3_verify.py --scan
```

to produce the authoritative `verification_report.json` on the frozen pod3 agents tree; the report
records per-file relative path, size, mtime UTC/ns, sha256, parse errors, classification, full
verification result, and summaries for all/other/self agents plus baseline-beating valid witnesses.

## Commands used (pinned environment)

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w22
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pod3_verify.py --selftest
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pod3_verify.py --seeds
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pod3_verify.py --crosscheck
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pod3_verify.py --scan   # authoritative report pending hard-sync rerun
```

## Falsifier / limitations

- Falsifier for a discrete claim: any pair with exact cyclic Chebyshev distance <= 1 (method B
  reports the pair indices and distance; method A reports nonzero `A & S`). Selftests exercise this.
- Falsifier for a torus claim: any pair with exact cyclic Linf `< 1` (literal Fraction loop for
  small M, exact scaled-integer candidate check for large M); selftests exercise `99/100`, `7/8`.
- A compact generator is only valid under the block-lemma product/concat schema; twisted glueings
  are reported unsupported, not silently accepted. Streaming is optional above the threshold but
  the block-lemma proof remains exact. Factor `sha256`/`seed_sha256` checks use bytes on disk.
- Timings are wall-clock on a heavily contended multi-agent host and are not algorithmic claims.
- No closed bucket/upper-bound proposals; this is an exact lower-bound witness verifier only.
