# qd-p3-w16 — d=12 lifted products / twisted multi-block gluing (Part B non-K5, seat 5/12)

- **Agent / pod:** `qd-p3-w16` (direct worker of `qd-pod3`, Pod 3 `pod3_lower_bound`), no further agents spawned.
- **Seat:** `nonK5` — d=12 lifted products / twisted multi-block gluing.
- **Write scope:** this directory only. No git, no installs, no protected-path edits.
- **Environment:** every command below uses `CUDA_VISIBLE_DEVICES=""` and the pinned
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no `__pycache__` left.
- **Status:** `completed (exact finite arithmetic / exhaustive products; negative for baseline beat)`.

## Headline result (honest)

**No baseline-beating or threshold-reaching d=12 witness was found. No corridor movement.**
The d=12 baseline threshold is `M >= 1,434,689` (root `3.258840818...` > `B=3.2588407547461085`).

1. **d=2 exact value is 10, not 11.** Exact exhaustive DP over the 29 independent
   C7 layer subsets × 7 cyclic layers gives `alpha(C7^2)=10`; independent HiGHS
   MILP on the 49-vertex conflict graph gives optimum 10 (gap 0, status Optimal).
   Hence the `d2 M=?` factor is exactly `10`.
2. **All pure products of known packings at d=12 are strictly below threshold.**
   All 76 known-factor integer partitions of 12 (and 72 irreducible seed-factor
   multisets) were enumerated with exact big-int comparison: **0 beat the baseline**.
   Best pure product is
   `d7 M3686 × d5 M367 = 1,352,762` (root `3.242911645231405...`), short of
   the d=12 threshold by **81,927** (exact inequality False).
3. **Gao gluing from extracted gadgets does not reach threshold.**
   Exact private-pair censuses and gadgets were extracted for d=4,5,6,7,8
   (plus the stronger canonical PS d5 profile from read-only prior data).
   For every binary partition of 12 the exact Gao upper bound
   `a1*a2 + t1*t2` (using exact distinct-centre bounds and `s<=a`) is below
   `1,434,689`; the largest is **1,367,882** for partition `2+10` (using the
   canonical d10 profile and `t2<=4, s2<=10`), short by 66,807.
   Actual extracted-profile Gao products do not improve the best pure product
   (`5+7 -> 1,352,762`, `4+8 -> 1,311,444`, `6+6 -> 1,227,504`).
4. **Twists are size-neutral or destroyed.** Fiber-wise phase shears
   `(a,b) -> (a+phi(b), b)` map an independent product bijectively to an
   independent set of exactly the same size (verified exactly on the d4×d4
   analogue, M=11,664). Every single-coordinate non-unit multiplier
   `x_j -> a x_j`, `a∈{2,3,4,5}`, kills independence of the d5 seed
   (20/20) and d7 seed (28/28) with explicit conflicts; consequently any
   non-automorphism diagonal multiplier destroys the d12 product slices.
5. **Translated domain-wall layering is blocked at high density.**
   The closed neighborhood `N(I)` covers the *entire* grid for the d5 seed
   (16,807/16,807), canonical PS d5 code, and d7 seed (823,543/823,543).
   Hence for a d11 product code `A=C6×I5`, `N(A)=Z7^11`; no nonempty translate
   `A+Delta` can be cross-independent from `A`, so one-coordinate layered
   constructions using translated copies of the full d11 code have at most
   one nonempty layer. (Arbitrary non-translate layers are not excluded; not
   claimed as a proof.)

**Best exact finite objects in this seat:** pure-product and Gao actual best
`d=12, M=1,352,762` (compact arithmetic certificate only; not materialized as
a full 1.35M-point JSON because it does not reach the threshold).

## Exact commands and captured outputs

All commands run from this directory (`.../agents/qd-p3-w16/`) with
`CUDA_VISIBLE_DEVICES=""` and `PY=/opt/homebrew/opt/python@3.15/bin/python3`:

```bash
$PY -B -W error d2_exact.py                 # -> d2_exact_results.json, d2_exact_stdout.txt
$PY -B -W error prepare_factors.py          # -> factors/, factors_manifest.json, prepare_factors_stdout.txt
# pinned verifier on each factor witness (from campaign root):
cd <campaign root>
$PY -B -W error checks/verify_lower_and_quantum.py --witness <worker>/factors/factor_d8_M12143.json --json-out <worker>/verifier_reports/factor_d8_M12143.json
# (same for d1,d2,d3,d4,d5,d6,d7,d9,d10; see verifier_reports/ and verifier_summary.json)
cd <worker>
$PY -B -W error product_enum.py             # -> product_enum_results.json, product_enum_table.md, product_enum_stdout.txt
$PY -B -W error gao_extract.py              # -> gao_extract_results.json, gao_extract_stdout.txt (exit 0)
$PY -B -W error gao_products.py             # -> gao_products_results.json, gao_products_stdout.txt
$PY -B -W error twist_checks.py             # -> twist_checks_results.json, twist_checks_stdout.txt
# d2 all-max-codes private-pair census (small, captured):
$PY -B -W error -  # inline invocation saved in d2_max_codes_census.json / d2_max_codes_census_stdout.txt
```

### Pinned verifier results

`checks/verify_lower_and_quantum.py` v1.1.0 accepted the factor witnesses for
`d=1 M3, d=2 M10, d=3 M33, d=4 M108, d=5 M367, d=6 M1120, d=7 M3686,
d=8 M12143, d=9 M39636, d=10 M134705` (all `ok=true`, `accepted=true`,
`beats_certified_baseline=false`; reports in `verifier_reports/`, summary in
`verifier_summary.json`). `d=11 M=411040 = d6×d5` is materialized in
`factors/factor_d11_M411040.json`; its independence follows from the exact
Cartesian block lemma of verified d6 and d5; the pinned verifier was not
separately run on the 411,040-point d11 file before wrap-up.
No `>=1,434,689` d=12 witness exists in this directory (`witness_path: null`).

## Exact numerical results

### d=2 exact (`d2_exact_results.json`)

- DP: `alpha(C7^2)=10`, 29 layer states, witness 10 points, direct independent True.
- HiGHS MILP: status 0 Optimal, M=10, gap 0, 0.13 s, witness independent True.
- DP == MILP: **True**. Therefore the d2 factor is exactly **10**.
- All 980 maximum d2 codes: private-pair histogram
  `{(5 pairs,3 centres):392, (4 pairs,4 centres):588}`; max private pairs 5,
  max distinct centres 4 (`d2_max_codes_census.json`). Hence any
  endpoint-disjoint selected-pair count at d2 is at most 4.

### Pure products, d=12 (`product_enum_results.json`, `product_enum_table.md`)

Best 12 rows (factors are irreducible seed dimensions; exact product sizes):

| rank | factors | M | M^(1/12) | shortfall to 1,434,689 | beats B |
|---:|---|---:|---:|---:|:---:|
| 1 | 5+7 | 1352762 | 3.24291164523140512064 | 81927 | False |
| 2 | 2+10 | 1347050 | 3.24176833886561687463 | 87639 | False |
| 3 | 2+5+5 | 1346890 | 3.24173624953625308084 | 87799 | False |
| 4 | 4+8 | 1311444 | 3.23453964986402041328 | 123245 | False |
| 5 | 3+4+5 | 1307988 | 3.23382846855008217187 | 126701 | False |
| 6 | 4+4+4 | 1259712 | 3.22370979547062575866 | 174977 | False |
| 7 | 6+6 | 1254400 | 3.22257477860517738713 | 180289 | False |
| 8 | 1+5+6 | 1233120 | 3.21798324449941511003 | 201569 | False |
| 9 | 3+3+6 | 1219680 | 3.21504575913855486279 | 215009 | False |
| 10 | 2+3+7 | 1216380 | 3.21431996558326413224 | 218309 | False |
| 11 | 2+2+8 | 1214200 | 3.21386156776762063329 | 220389 | False |
| 12 | 1+1+10 | 1212345 | 3.21343006124200025554 | 222344 | False |

Counts: 76 known-factor integer partitions of 12, 72 irreducible products,
**0 baseline-beating**. Exact threshold `M_min(12)=1,434,689` (pure integer
`32588407547461085^12 // 10^192 + 1`).

### Gao gadgets (`gao_extract_results.json`, `gao_products_results.json`)

Extracted representative profiles `(a,t,s,o,h,v)` (exact checks in script):

| factor | profile | source / method |
|---|---|---|
| d4 M108 | `(108,2,108,102,2,4)` | exhaustive partial orientations + translation X (all 2401 shifts) |
| d5 seed M367 | `(367,4,367,349,9,9)` | exhaustive partial orientations (1322 valid states), reproduces prior w07 |
| d5 canonical PS (prior read-only) | `(367,8,367,322,26,19)` | prior w09 decoded public Repo PS code |
| d6 M1120 | `(1120,164,956,956,0,0)` | heuristic max independent private-neighbour subset (not best-tradeoff) |
| d7 M3686 | `(3686,507,3179,3179,0,0)` | same heuristic |
| d8 M12143 | `(12143,967,11176,11176,0,0)` | same heuristic |
| d1 M3 | `(3,1,3,1,1,1)` | exhaustive |
| d3 M33 | `(33,1,33,30,1,2)` | exhaustive |
| canonical d10 | `(134753,5152,134689,105709,14490,14490)` | exact Gao self-product of canonical d5; reproduces prior d10 134753 |
| seed d10 | `(134705,2792,134689,122125,6282,6282)` | exact Gao self-product of seed d5 profile; matches seed M=134705 |

Exact private-pair censuses (own box-sum computation):
d4: 6 pairs / 6 centres; d5 seed: 7 / 7; d6 M1120: 238 pairs / 234 centres;
d7 M3686: 1261 / 1257; d8 M12143: 2194 / 1866.
`d6,d7,d8` profiles are only weak representatives found by the heuristic
(large t, reduced X); they are not used for positive claims, only as actual
extracted examples. The binary-partition Gao bounds use only the exact census
t-bounds and `s<=a`.

Rigorous binary Gao upper bounds (`a1*a2 + t1*t2`, or tighter canonical d10
profile for 2+10):

| partition | pure product | Gao upper bound | beats threshold 1,434,689? | actual extracted Gao M |
|---|---:|---:|:---:|---:|
| 1+11 | 1233120 | 1236396 | False | — |
| 2+10 | 1347050 | **1367882** (canonical d10 actual profile, t2<=4,s2<=10) | False | — (only trivial t2=0 gives 1347530) |
| 3+9 | 1307988 | 1308156 | False | — |
| 4+8 | 1311444 | 1322640 | False | 1311444 (=pure) |
| 5+7 | 1352762 | 1361561 | False | 1352762 (=pure) |
| 6+6 | 1254400 | 1309156 | False | 1227504 |

Best actual extracted Gao product over all binary/multi-factor compositions:
**1,352,762** (= the pure d5×d7 product; 5+7 with either canonical or seed
d5 profile and extracted d7 profile). Multi-factor actual bests include
`1+1+5+5 -> 1,352,298`, `2+5+5 -> 1,347,530`, `3+4+5 -> 1,310,002`,
`4+4+4 -> 1,260,952`. The `iterated_upper_bound_M` values in
`gao_products_results.json` for multi-factor partitions are explicitly
labeled loose diagnostics (they assume `t=t_max` and `s=a` simultaneously and
compound the bound); they are not used as a proof. Also `d2` and `d1` gadget
extractions are only representatives/trivial for actual products; the d2
census bound `t2<=4, s2<=10` is exact.

### Twists / domain walls (`twist_checks_results.json`)

- Fiber shear on d4×d4: raw 11,664 pairs → 11,664 distinct image points,
  exactly independent by bitset + direct-bucketed methods (phi linear random
  fixed seed). General proof for d12: `b≠b'` separated in B; `b=b'` is a
  translate of independent A. Size exactly `|A||B|`, no gain.
- Single-coordinate multipliers `a∈{2,3,4,5}`: d5 seed 20/20 killed (5 coords ×4),
  d7 seed 28/28 killed (7×4); exact conflicting pairs recorded in JSON.
- Neighborhood coverage: d5 seed 16,807/16,807 (100%), canonical PS d5
  16,807/16,807, d7 seed 823,543/823,543. So for product `A=C6×I5`,
  `N(A)=Z7^11`; translated full-code layers cannot be cross-independent.

## Files

- `d2_exact.py`, `d2_exact_results.json`, `d2_exact_stdout.txt`,
  `witness_d2_M10.json`, `d2_max_codes_census.json`,
  `d2_max_codes_census_stdout.txt`
- `z7common.py`, `prepare_factors.py`, `prepare_factors_stdout.txt`,
  `factors/` (factor witnesses d1..d11), `factors_manifest.json`,
  `inputs/` (read-only seed/reference copies with attribution),
  `verifier_reports/`, `verifier_summary.json`
- `product_enum.py`, `product_enum_results.json`, `product_enum_table.md`,
  `product_enum_stdout.txt`
- `gao_extract.py`, `gao_extract_results.json`, `gao_extract_stdout.txt`,
  `small_gadgets.py`, `small_gadgets_results.json`, `gao_products.py`,
  `gao_products_results.json`, `gao_products_stdout.txt`
- `twist_checks.py`, `twist_checks_results.json`, `twist_checks_stdout.txt`
- `submission.json`, this `README.md`

## Honest limitations / blockers

- No candidate reached `M >= 1,434,689`; no baseline-beating witness exists here.
  Therefore no 1.35M-point d=12 JSON was materialized or verifier-run (the
  threshold instruction only requires materializing a reaching candidate).
- The d12 actual best is certified only by exact pure-product block arithmetic
  and exact factor witness checks (d5, d7 pinned verifier accepted).
- The heuristic d6/d7/d8 gadgets are weak; better gadget profiles may exist.
  The binary-partition upper bounds do not depend on those profiles. Multi-factor
  Gao constructions were evaluated with the extracted/representative profiles
  only; no exhaustive proof over all possible multi-factor gadgets is claimed.
- The failed/aborted `small_gadgets.py` d2 full-search attempt (interrupted at
  wrap-up, no result file written) is not used; only the exact d2 census
  `t<=4, centres<=4` and `alpha(C7^2)=10` are used.
- Arbitrary non-translate domain-wall layer sets and union-of-shifted-code
  searches at d12 were not completed/excluded; only the translated-full-code
  layered mechanism is exactly blocked by the full neighborhood coverage.

Machine-readable summary: `submission.json`.
