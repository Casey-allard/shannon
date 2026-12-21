# lq-p3-w01 — seed audit and exact threshold comparator

- **Agent:** `lq-p3-w01` (direct worker, Pod 3 — composition/blow-up/asymptotic lift engine)
- **Timeline:** tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3`; shared task `task-24`
- **Status:** `computer-assisted (exact arithmetic)`
- **Write scope:** only `runs/round1/pod3_blowup/agents/lq-p3-w01/`
- **Claim:** The five campaign seeds (d=4..8, M=108/367/1118/3686/12143) are
  valid, distinct, zero-conflict independent sets in `Z_7^d` verified by two
  independent exact methods; **none** beats the certified baseline
  `B = 32588407547461085 / 10^16 = 3.2588407547461085` (exact pure-integer test); the
  least integer sizes that would beat `B^d` are tabulated for d=4..20, with
  d=4 M=113 and d=5 M=368 as the explicit small-dimension examples. The
  `vartheta(C7)` comparison is provided only as a certified auxiliary algebraic
  check.

No new lower-bound witness is constructed or claimed here. The seeds are
read-only inputs, not candidate records, and this work does not move the
certified corridor.

## Files

| file | purpose |
|---|---|
| `exact_baseline.py` | pure-integer baseline comparator, certified algebraic `vartheta` auxiliary comparator, d=4..20 table builder, `--selftest`, CLI for any `(M,d)` |
| `audit_seeds.py` | seed parser/hasher, two independent exact verifiers, full audit output builder, `--selftest`, CLI |
| `seed_audit.json` | exact captured audit output (hashes, counts, both methods, baseline/vartheta relations, threshold examples) |
| `threshold_table.json` | exact d=4..20 table with full integer `lhs`/`rhs`, booleans, 80-digit display roots, auxiliary `vartheta` columns |
| `threshold_table.md` | human-readable rendering of the same table |
| `selftest_exact_baseline.json` | 60/60 exact comparator self-test checks |
| `selftest_seed_audit.json` | 59/59 parser + two-method + comparator self-test checks |
| `submission.json` | machine-readable submission index with sha256s |

## Exact baseline definition and integer comparator

The campaign baseline is the rational

```
B = 32588407547461085 / 10^16 = 3.2588407547461085
```

For positive integers `M,d`, `exact_baseline.py` decides `M > B^d` **only** by
the exact integer inequality

```
M * 10^(16*d) > 32588407547461085^d
```

No floating point or Decimal value is used for any decision. `floor(B^d)` is
`32588407547461085^d // 10^(16*d)`; the least integer that beats the baseline
is `floor(B^d) + 1`. Every row's `exact_integer_test` in `threshold_table.json`
contains the full-precision `lhs` for `M_min`, the full `rhs`, and the booleans
`M_min_beats = true` and `M_prev_beats = false`, certifying minimality by exact
integer arithmetic.

The auxiliary `vartheta(C7) = 7*cos(pi/7)/(1+cos(pi/7))` comparator uses exact
algebraic bounds: `c = 2*cos(pi/7)` is the unique root in `(1,2)` of
`x^3 - x^2 - 2x + 1`; dyadic rationals `L/2^k < c < H/2^k` are obtained by
exact integer-sign bisection, giving
`vartheta in [7L/(2^(k+1)+L), 7H/(2^(k+1)+H)]`. The endpoints are exact
`Fraction`s; `M` is compared with exact rational `d`-th powers and the bracket
is refined until unambiguous. The 80-digit Decimal strings are for display
only. This `vartheta` comparison is explicitly auxiliary and is **not** the
baseline comparator.

## Seed parsing and hashes

Parsers ignore blank lines and lines whose stripped text starts with `#`.
Counts: d6 has 1 comment line, d8 has 2 comment lines; there are 0 blank lines
in all five files. All coordinates are integers in `[0,6]`, all points are
distinct, and parsed counts are exactly 108, 367, 1118, 3686, 12143.

Raw-file sha256 values match the prefixes published in `seeds/README.md`:

| d | file | points | sha256(raw file) |
|---:|---|---:|---|
| 4 | `seeds/d4_M108.txt` | 108 | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` |
| 5 | `seeds/d5_M367.txt` | 367 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` |
| 6 | `seeds/d6_M1118.txt` | 1118 | `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a` |
| 7 | `seeds/d7_M3686.txt` | 3686 | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` |
| 8 | `seeds/d8_M12143.txt` | 12143 | `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59` |

Canonical parsed-coordinate hash: sorted lexicographic list of integer
`d`-tuples, one tuple per line as `c0 c1 ... c(d-1)\n` in ASCII, terminal
newline included (set semantics). The parsed-order hash uses the same encoding
without sorting (included in `seed_audit.json` for d6, whose file order is not
sorted).

| file | sha256(canonical sorted coordinates) | canonical byte length |
|---|---|---:|
| `d4_M108.txt` | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` | 864 |
| `d5_M367.txt` | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` | 3670 |
| `d6_M1118.txt` | `ebe49c42936d07f0c1c94033232f80f1f445960cb7f046fba81491a480e36681` | 13416 |
| `d7_M3686.txt` | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | 51604 |
| `d8_M12143.txt` | `98c7c85c01b72933481838960ce4be48f61afa77a283da6899d3dd088a21e18c` | 194288 |

(d4, d5, d7 and d8 files are already in lexicographic order, so their sorted
canonical hash coincides with the raw-file hash; d6's does not.)

## Two independent exact verification methods

### Method 1 — big-integer bitmask / box packing in `Z_7^d`

For each point `x`, mark the `2^d` directed unit-cube cells `x + {0,1}^d`
modulo 7 in every coordinate (encoding cells as base-7 integers
`sum x_i*7^i`, 64-bit chunks held in Python big-integer words, then assembled
into one Python `int`).

Exact equivalence to zero conflicts: the boxes `B_x = x + {0,1}^d` and
`B_y = y + {0,1}^d` intersect iff in every coordinate
`{x_i, x_i+1} ∩ {y_i, y_i+1} != ∅ (mod 7)` iff `y_i - x_i in {-1,0,1} mod 7`
for every coordinate iff `x,y` are equal or adjacent in `C7^{⊠d}`. Hence the
set is a valid independent set iff all `M * 2^d` marked cells are distinct. The
routine detects any duplicate bit (and reports the colliding cell and pair),
then checks `bit_count == 2^d * M` both per-word and on the assembled integer.

### Method 2 — direct pairwise cyclic-coordinate loop

Every unordered pair is visited exactly once. Pairs whose first-coordinate
cyclic distance is `>= 2` are independent immediately (counted as auto-safe);
all pairs with first-coordinate cyclic distance `<= 1` are explicitly checked
coordinate by coordinate using exact integer
`dist = min(|x_i-y_i|, 7-|x_i-y_i|)`. A pair is a conflict iff every coordinate
has `dist <= 1`. Buckets are same-coordinate-0 buckets and the 7 adjacent cyclic
bucket pairs `(0,1),(1,2),...,(6,0)`; their pair counts plus auto-safe pairs sum
exactly to `M(M-1)/2`.

For d <= 6 the optimized direct loop was additionally cross-checked against a
fully naive `O(M^2 d)` loop (all pairs, no bucket filter); all agreed with zero
conflicts.

### Audit results

| d | M | Method 1 cells marked (expected) | Method 2 pairs all-coord checked | total pairs | conflicts | valid |
|---:|---:|---:|---:|---:|---:|---|
| 4 | 108 | 1728 (1728) | 2445 | 5778 | 0 | yes |
| 5 | 367 | 11744 (11744) | 28681 | 67161 | 0 | yes |
| 6 | 1118 | 71552 (71552) | 264950 | 624403 | 0 | yes |
| 7 | 3686 | 471808 (471808) | 2909604 | 6791455 | 0 | yes |
| 8 | 12143 | 3108608 (3108608) | 31496385 | 73720153 | 0 | yes |

Method 1's assembled full-integer bit counts equal the expected cells
(1728, 11744, 71552, 471808, 3108608) and the full bit lengths are
2400, 16807, 117649, 823542, 5764458 respectively. Both methods pass and agree
on all five seeds; all counts, distinctness and coordinate ranges pass.

## No seed beats the baseline

Exact pure-integer results for all five seeds (`seed_audit.json`):

| d | M | exact relation | beats B? | floor(B^d) | min M to beat B | M deficit | M^(1/d) (80-digit display) |
|---:|---:|---|---:|---:|---:|---:|---|
| 4 | 108 | `108*10^64 <= 32588407547461085^4` | no | 112 | 113 | 5 | `3.223709795470625758660014...` |
| 5 | 367 | `367*10^80 <= 32588407547461085^5` | no | 367 | 368 | 1 | `3.257865966783515950412479...` |
| 6 | 1118 | `1118*10^96 <= 32588407547461085^6` | no | 1197 | 1198 | 80 | `3.221614964573153016379621...` |
| 7 | 3686 | `3686*10^112 <= 32588407547461085^7` | no | 3903 | 3904 | 218 | `3.232272032089433468687568...` |
| 8 | 12143 | `12143*10^128 <= 32588407547461085^8` | no | 12720 | 12721 | 578 | `3.239968212766996794644899...` |

(The full 80 digits are in `seed_audit.json`; the row values above are
truncated for readability. `M*10^(16d)` is exact and the inequality is checked
in pure integer arithmetic.)

Explicit threshold confirmations requested:

- **d=4, M=113 would beat the baseline:** `113*10^64 > 32588407547461085^4`
  is `true` (and `112*10^64 > ...` is `false`; `floor(B^4)=112`).
- **d=5, M=368 would beat the baseline:** `368*10^80 > 32588407547461085^5`
  is `true` (and `367*10^80 > ...` is `false`; `floor(B^5)=367`).
- These are threshold statements only; no such witness is constructed here.
  Both still lose to the auxiliary `vartheta` thresholds (min M 122 at d=4,
  402 at d=5). The seed comparison to `vartheta` is also negative for all five
  seeds (auxiliary check).

## Threshold table d=4..20 (exact)

`floor(B^d)+1` is the minimal integer `M` with `M > B^d`. The exact-test column
shows the pure-integer `>` test at `M_min` (`True`) and at `M_min-1` (`False`).
The last two columns are the auxiliary `vartheta(C7)` floor and minimal
baseline-beating integer; the `root_80` columns are 80-digit Decimal display
roots only.

| d | floor(B^d) | min M beating B | M_min exact test | root_80(M_min^(1/d)) | floor(vartheta^d) (aux) | min M beating vartheta (aux) |
|---:|---:|---:|---|---|---:|---:|
| 4 | 112 | 113 | PASS: 113*10^64 > 32588407547461085^4 = True; 112*10^64 > ... = False | 3.26039043869513416409975227771028276055980250972376120781782631514150564778029530 | 121 | 122 |
| 5 | 367 | 368 | PASS: 368*10^80 > 32588407547461085^5 = True; 367*10^80 > ... = False | 3.25963943869265804090575803890586102063961371083820356635287096443792796962855963 | 401 | 402 |
| 6 | 1197 | 1198 | PASS: 1198*10^96 > 32588407547461085^6 = True; 1197*10^96 > ... = False | 3.25893828573935883849830993553875711026204317648721003344319553444540940442072001 | 1333 | 1334 |
| 7 | 3903 | 3904 | PASS: 3904*10^112 > 32588407547461085^7 = True; 3903*10^112 > ... = False | 3.25891347402124545003407262141909897669704693015586658182179009270188526536912390 | 4424 | 4425 |
| 8 | 12720 | 12721 | PASS: 12721*10^128 > 32588407547461085^8 = True; 12720*10^128 > ... = False | 3.25885589481464525469439235396323641674653812786580405276316294588557598682940752 | 14677 | 14678 |
| 9 | 41454 | 41455 | PASS: 41455*10^144 > 32588407547461085^9 = True; 41454*10^144 > ... = False | 3.25884798272934297676996383438381602606185214505297734699087663816347597381968523 | 48696 | 48697 |
| 10 | 135092 | 135093 | PASS: 135093*10^160 > 32588407547461085^10 = True; 135092*10^160 > ... = False | 3.25884184801558543308858222079615826284246949631759972843834011717770735339544104 | 161557 | 161558 |
| 11 | 440245 | 440246 | PASS: 440246*10^176 > 32588407547461085^11 = True; 440245*10^176 > ... = False | 3.25884136230674555559514126313132804058358056416194072358374001815314372915958473 | 535995 | 535996 |
| 12 | 1434688 | 1434689 | PASS: 1434689*10^192 > 32588407547461085^12 = True; 1434688*10^192 > ... = False | 3.25884081821837697643851109145952683792283847507694650157357281518585981420450855 | 1778254 | 1778255 |
| 13 | 4675421 | 4675422 | PASS: 4675422*10^208 > 32588407547461085^13 = True; 4675421*10^208 > ... = False | 3.25884076059940230130570140738011436129104287147348036032574030660603973796321468 | 5899655 | 5899656 |
| 14 | 15236455 | 15236456 | PASS: 15236456*10^224 > 32588407547461085^14 = True; 15236455*10^224 > ... = False | 3.25884076385956362862214898438843642781525196057808131709061836602523284152695201 | 19573094 | 19573095 |
| 15 | 49653181 | 49653182 | PASS: 49653182*10^240 > 32588407547461085^15 = True; 49653181*10^240 > ... = False | 3.25884075550437190653401961046407878770044799108790031154346638435526955151685372 | 64937012 | 64937013 |
| 16 | 161811812 | 161811813 | PASS: 161811813*10^256 > 32588407547461085^16 = True; 161811812*10^256 > ... = False | 3.25884075532553633849165321645711966194209754260142632464251086325775546185327448 | 215439395 | 215439396 |
| 17 | 527318929 | 527318930 | PASS: 527318930*10^272 > 32588407547461085^17 = True; 527318929*10^272 > ... = False | 3.25884075499926246435440739318229633589488083609482162528129056343568575481499987 | 714756218 | 714756219 |
| 18 | 1718448417 | 1718448418 | PASS: 1718448418*10^288 > 32588407547461085^18 = True; 1718448417*10^288 > ... = False | 3.25884075479207146657802803576654025987533167554980413805568105688028264292110498 | 2371323266 | 2371323267 |
| 19 | 5600149738 | 5600149739 | PASS: 5600149739*10^304 > 32588407547461085^19 = True; 5600149738*10^304 > ... = False | 3.25884075477411275928164687971841084084375614827933283183519130534176777296895172 | 7867261438 | 7867261439 |
| 20 | 18249996199 | 18249996200 | PASS: 18249996200*10^320 > 32588407547461085^20 = True; 18249996199*10^320 > ... = False | 3.25884075475365964034956869993192635967326971748962186156706880459503359813619815 | 26100955285 | 26100955286 |

The pure-integer baseline thresholds d=5..16 agree exactly with the published
`TARGETS.md`/`COMMON_BRIEF.md` values (368, 1198, 3904, 12721, 41455, 135093,
440246, 1434689, 4675422, 15236456, 49653182, 161811813); d=4 is 113. The
auxiliary `vartheta` floors for d=1..7 from the obstruction map
(`[3,11,36,121,401,1333,4424]`) are reproduced by the exact algebraic
comparator as a self-test. Display-only `vartheta(C7)` value at 80 digits:
`3.31766720739409539273320829807238137146193102199667737918055132200577443530933045`
(certified bracket endpoints in `threshold_table.json`).

## Exact commands

All runs use the pinned environment and write only inside this agent directory.

```bash
AGENT_DIR="research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w01"

# exact comparator self-test (60/60 pass)
cd "$AGENT_DIR" && CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  exact_baseline.py --selftest --out selftest_exact_baseline.json

# audit parser/two-method/comparator self-test (59/59 pass)
cd "$AGENT_DIR" && CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  audit_seeds.py --selftest --out selftest_seed_audit.json --quiet

# full seed audit (writes seed_audit.json; exits nonzero on any failure)
cd "$AGENT_DIR" && CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  audit_seeds.py --out seed_audit.json --quiet

# threshold table d=4..20
cd "$AGENT_DIR" && CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  exact_baseline.py --table --dmin 4 --dmax 20 --json --out threshold_table.json
cd "$AGENT_DIR" && CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  exact_baseline.py --table --dmin 4 --dmax 20 --out threshold_table.md
```

### General CLI for any integer `(M,d)`

`exact_baseline.py --M M --d d` accepts any positive integers. It emits JSON
with `baseline.beats_baseline` (pure-integer decision), the exact `lhs`/`rhs`
and `lhs-rhs` margin, the minimal `M` for that dimension, the 80-digit display
root, and the auxiliary certified `vartheta` decision. It always exits 0 for a
valid input; the decision is in the JSON (`baseline.beats_baseline`,
`vartheta_aux.beats_vartheta`). Verified quick checks:

| M | d | beats baseline? | beats vartheta (aux)? |
|---:|---:|---:|---:|
| 108 | 4 | false | false |
| 113 | 4 | true | false |
| 367 | 5 | false | false |
| 368 | 5 | true | false |
| 121 | 4 | true | false |
| 122 | 4 | true | true |

`audit_seeds.py --seeds-dir DIR --out FILE` can re-audit any directory laid
out like `seeds/` with the same file names; default points at the campaign
`seeds/` directory. `--selftest` exercises valid fixtures (including cyclic
wrap-around boundary cases `(6,0)` vs `(0,0)` conflict and `(6,0)` vs `(1,0)`
safe) and intentionally invalid fixtures (adjacent points, duplicates,
wrong arity, non-integer tokens) through both exact methods, plus the known
baseline and `vartheta` thresholds.

## Lessons for Round-2 lifting

- The exact integer test is cheap and unambiguous; any product lift of sizes
  `M_i` in dimensions `d_i` must be checked with
  `(prod M_i) * 10^(16 sum d_i) > 32588407547461085^(sum d_i)`, never a float
  root. The same comparator handles all lifted dimensions.
- Current seed deficits to the baseline threshold are small at d=5 (1 point:
  367 -> 368) and moderate at d=4 (5 points: 108 -> 113), d=6 (80), d=7 (218),
  d=8 (578). d=5 M=368 is the closest threshold to the existing seed, but a
  hypothetical d=4 M=113 or d=5 M=368 still lies below the auxiliary `vartheta`
  thresholds (122 and 402).
- Product lifts of the verified seeds (e.g. d=9 from d=4*5) multiply sizes;
  for example 108*367 = 39,636 at d=9, which is below the baseline threshold
  41,455 at d=9 (`floor(B^9)=41,454`). Exact comparator arithmetic should be
  applied before materialising any large product witness; compact generators
  need the same exact block-lemma verification.

## Limitations

- No new lower-bound witness was built. `M=113` at d=4 and `M=368` at d=5 are
  threshold examples ("would beat"), not claimed packings.
- The `vartheta(C7)` decision uses exact rational interval arithmetic (stronger
  than 60-digit Decimal) but is auxiliary; it is not used to claim baseline
  record status.
- Seed files are read-only; sha256s are taken from the unmodified campaign
  `seeds/` inputs and match the published prefixes.
