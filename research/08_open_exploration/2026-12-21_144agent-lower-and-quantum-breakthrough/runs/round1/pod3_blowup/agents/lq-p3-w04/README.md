# lq-p3-w04 — Exact rational continuous-torus packing ⇄ discrete `Z7^d` witness lift

**Agent:** `lq-p3-w04` (Pod 3, composition/blow-up/asymptotic lift engine)
**Timeline tree:** `tree-cf3b9aaf4be9b9c1`; **tasks:** `lq-pod3`; **shared task:** `task-24`
**Run directory:** `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w04/`
**Status:** `proved (written proof)` + exact computer-assisted checks (`all_checks_passed=true`, see `tests.json`).
**Pinned interpreter:** `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (Python 3.15.0, numpy 2.5.4).
**Baseline:** `B = 32588407547461085 / 10^16 = 3.2588407547461085`. No new record is claimed here: all five seed sizes are below `B` (`beats_baseline=false`); the contribution is the exact lift theorem and its executable CLIs/verification.

---

## 1. Result in one paragraph

Let `T^d = (R / (7/2) Z)^d` with cyclic coordinate distance
`d_T(x_i,y_i) = min(|x_i-y_i|, 7/2 - |x_i-y_i|)` for coordinates in `[0,7/2)`, and let
`Z_7^d` carry the cyclic coordinate distance `d_7(a_i,b_i)=min(|a_i-b_i|,7-|a_i-b_i|)`.
Define the **floor map**

```
T(x)_i = floor(2*x_i) mod 7  in {0,1,2,3,4,5,6},      x_i in [0,7/2),
```

and the **reverse lift**

```
L(a)_i = a_i / 2  in {0, 1/2, 1, 3/2, 2, 5/2, 3} subset [0,7/2).
```

**Theorem.** (i) If `d_T(x_i,y_i) >= 1` for some coordinate `i`, then
`d_7(floor(2*x_i), floor(2*y_i)) >= 2`.  Hence `T` sends every finite torus packing
(pairwise cyclic `L∞ >= 1`) **injectively** onto a `Z_7^d` independent set
(pairwise cyclic `L∞ >= 2`) of the same cardinality.  (ii) `L` is an exact isometric
embedding of `Z_7^d` into the torus, `d_T(a/2,b/2) = d_7(a,b)/2`, and it is a section:
`T(L(a)) = a`.  (iii) Therefore, for **every** finite dimension `d >= 1`,

```
max { |P| : P subset (R/(7/2)Z)^d finite, cyclic L∞ distance >= 1 between distinct points }
   =  alpha(C_7^{⊠ d})
   =  max { |I| : I subset Z_7^d, cyclic L∞ distance >= 2 between distinct points }.
```

So the continuous-torus packing problem is **exactly equivalent in achievable M**
(not merely asymptotically) to the discrete `Z_7^d` problem, and
`Theta(C_7) = sup_d M_torus(d)^{1/d} = lim_d alpha(C_7^{⊠ d})^{1/d}`: any exact
rational `M`-point torus packing in dimension `d` certifies `Theta(C_7) >= M^{1/d}`.
All five seed codes (`d=4..8, M=108,367,1118,3686,12143`) are reverse-lifted to exact
rational torus packings with minimum torus distance exactly `1`, and floor-mapped back
to the identical integer codes.

---

## 2. Complete proof of the floor compression lemma (all boundary cases)

### Lemma 1 (floor compression)

For `x,y in [0,7/2)`:

```
min(|x-y|, 7/2 - |x-y|) >= 1   ==>   min(|floor(2x)-floor(2y)|, 7 - |floor(2x)-floor(2y)|) >= 2.
```

**Proof.** Write `u=2x`, `v=2y`, so `u,v in [0,7)` and `floor(u),floor(v) in {0,...,6}`.
Assume `x >= y` without loss of generality and set `delta0 = x-y >= 0`. Since
`d_T(x,y) = min(delta0, 7/2 - delta0) >= 1`, we have

```
1 <= delta0 <= 5/2.
```

Let `Delta = u-v = 2*delta0`, so `Delta in [2,5]`. Put `a = floor(u)`, `b = floor(v)`.

* **Lower bound (`a-b >= 2`).** Because `u = v+Delta >= v+2` and `floor` is monotone,
  `a = floor(v+Delta) >= floor(v+2) = floor(v)+2 = b+2`.

* **Upper bound (`a-b <= 5`).** Because `u = v+Delta <= v+5`,
  `a = floor(v+Delta) <= floor(v+5) = floor(v)+5 = b+5`.

Thus `a-b in {2,3,4,5}` and the cyclic distance on `Z_7` is

```
d_7(a,b) = min(a-b, 7-(a-b)) in {2,3,3,2},  hence d_7(a,b) >= 2.  QED
```

### Boundary and wrap audit

* **No wrap ambiguity.** The representatives `a,b` already lie in `{0,...,6}`, so the
  "mod 7" in `T` is a no-op. The only way `d_7` could drop below 2 while `a-b>=2` is
  `a-b=6` (which gives cyclic distance 1). The upper bound rules this out:
  `a-b=6` would force `a=6,b=0`, i.e. `u in [6,7)`, `v in [0,1)`, hence
  `Delta = u-v > 5`, contradicting `Delta <= 5`. Equivalently, `Delta>5` means
  `d_T(x,y) = 7/2 - delta0 < 1`, so such a pair is not a packing pair.
* **Coordinate `x=0`.** `u=0`, `a=0`. **Coordinate `x=1/2`.** `u=1`, `a=1`
  (right-continuous staircase: `floor` is exact at the integer value). These are
  distinct images; the pair `(0,1/2)` has torus distance `1/2 < 1` and is not a packing
  pair anyway (it is listed in the below-threshold examples).
* **Coordinate `x -> 7/2` from below.** `x=7/2-eps`, `0<eps<=1/2`, gives
  `u=7-2eps in [6,7)`, `a=6`; `x=7/2` itself is excluded by the witness format
  (`0 <= x < 7/2`) and rejected by the CLI.
* **Boundary `x=3`.** `u=6`, `a=6`. The tight wrap pair `(x,y)=(3,1/2)` has
  `Delta=5`, `a-b=6-1=5`, discrete cyclic distance `min(5,2)=2` (OK).
* **Tight pairs attaining both extremes.**
  `(0,1) -> (0,2)` (`Delta=2`); `(0,5/2) -> (0,5)` (`Delta=5`, wrap);
  `(3,1/2) -> (6,1)` (`Delta=5`, wrap); `(7/4,11/4) -> (3,5)` (half-integer `u` boundary);
  `(41/12,29/12) -> (6,4)` (near-`7/2` boundary).
* **Injection on a packing.** If `x != y` are two points of a torus packing, by
  definition some coordinate `i` has `d_T(x_i,y_i) >= 1`; Lemma 1 gives
  `d_7(T(x)_i,T(y)_i) >= 2`, so in particular `T(x) != T(y)`. The same coordinate
  witnesses independence of the image. This argument avoids any separate assumption
  about `1/2`-boundaries.
* **Why injectivity is only asserted on packings.** `T` is not globally injective on
  the torus: `1/2` and `3/4` both map to `1` (torus distance `1/4`), and `0` and `1/4`
  both map to `0` (torus distance `1/4`). Neither pair is a valid packing pair. Also
  `T` is not a graph homomorphism for non-packing pairs: `(0,29/10)` has torus distance
  `3/5 < 1` but maps to `(0,5)` with discrete cyclic distance `2`. Only the forward
  implication on `d_T >= 1` pairs is needed and proved.
* **Exactness of `floor`.** For rational `x = n/q`, `2x` is a `Fraction` and
  `floor(2x) = (2n)//q` is computed by Python integer division; no float is used.

### Lemma 2 (reverse lift is an exact isometric section)

For `a,b in {0,...,6}`, `L(a)=a/2 in [0,7/2)` and

```
d_T(a/2, b/2) = min(|a-b|/2, 7/2 - |a-b|/2) = (1/2) min(|a-b|, 7-|a-b|) = d_7(a,b)/2.
```

Hence `d_T >= 1` iff `d_7 >= 2` coordinatewise; `L` maps `Z_7^d` independent sets of
size `M` to torus packings of size `M`; and `floor(2*(a/2)) = a`, so `T o L = id`.
All 49 pairs `(a,b)` and all 7 section values are tabulated exactly in `tests.json`
(`reverse_lift_identity_table.all_ok=true`, `reverse_lift_section_table.all_ok=true`).

### Theorem 3 (exact equality of achievable sizes)

For every `d`, Lemma 1 + injectivity gives a map from torus packings of size `M` to
discrete independent sets of size `M`; Lemma 2 gives the converse. Therefore the two
finite-`d` maxima are equal integers, attained by half-integer rational packings. The
argument works verbatim for real torus coordinates (replacing `2x` by a real number and
`floor(2x)` still lands in `{0,...,6}` since `2x<7`), so allowing irrational or real
centers does not enlarge the achievable sizes; the rational restriction is no loss.
Consequently `sup_d M_torus(d)^{1/d} = lim_d alpha(C_7^{⊠ d})^{1/d} = Theta(C_7)`, and
every exact torus packing of size `M` in dimension `d` is an exact lower-bound
certificate `Theta(C_7) >= M^{1/d}`.

---

## 3. Scripts and CLI

All scripts are self-contained in this directory and import `exact_core.py`.

| file | purpose |
|---|---|
| `exact_core.py` | exact `Fraction` maps/parsers, WITNESS_FORMAT validation, two independent exact discrete checks (2^d box packing bitmap; forbidden Chebyshev ball `{-1,0,1}^d\{0}`), exact min cyclic `L∞` (integer pairwise / tight-pair search), exact torus validation via half-integer reduction or integer scaling `m=2qx in Z_{7q}^d`. No floats enter acceptance decisions. |
| `torus_to_discrete.py` | CLI: read a `continuous_torus` witness JSON, verify it exactly, write a `discrete_z7` witness JSON, write an exact report with `min_cyclic_linf_torus` and `min_cyclic_linf_discrete`, hashes and both checks. Exit 0 accepted / 1 rejected / 2 I/O error. |
| `discrete_to_torus.py` | CLI: read a `discrete_z7` witness JSON, verify it exactly, write the reverse-lifted `continuous_torus` witness JSON (string rationals) and exact report; checks `T o L = id` and `d_T = d_7/2`. |
| `run_tests.py` | deterministic full suite; writes witness files, `reports/`, `fixtures/`, `tests.json`. |
| `tests.json` | complete exact test results, hashes, reports. |
| `run_tests.log` | captured stdout of the pinned run. |
| `reports/` | per-CLI exact verification reports (positive + all negative rejections). |
| `fixtures/negative/`, `fixtures/positive/` | JSON inputs used by the CLI self-tests. |

### Commands (exact)

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w04

# full deterministic suite (exit 0; writes tests.json, reports/, fixtures/ and witnesses)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_tests.py

# single lifts (examples; any output path allowed)
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  torus_to_discrete.py --input lq-p3-w04-continuous_torus-d5-M367-v1.json \
                       --output /tmp/d5_back.json --report /tmp/d5_back.report.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  discrete_to_torus.py --input lq-p3-w04-discrete_z7-d5-M367-v1.json \
                       --output /tmp/d5_torus.json --report /tmp/d5_torus.report.json
```

The CLIs reject (exit 1, no output written, exact reason in stderr/report): wrong
`kind`, malformed `witness_id`/`d`/`claimed_M`, point-length mismatch, floats (JSON
`0.5`, `1.0`, etc.), decimal/exponent strings (`"0.5"`, `"1e-1"`), booleans, coordinates
outside `[0,7/2)` (including `>= 7/2`, e.g. `"7/2"`, `"4"`, negative values), duplicate
points, and any pair violating the cyclic `L∞` threshold (exact `Fraction` distance
reported).

### Independent exact checks

Every materialized discrete witness is checked two independent ways, both exact integer
arithmetic:

1. **`method_1_box_packing_bitmap`** — the translates `p + {0,1}^d` (`p` a codeword) in
   `Z_7^d` must be pairwise disjoint; overlap is equivalent to a difference in
   `{-1,0,1}^d \ {0}`, i.e. zero conflict. Implemented as a `7^d` bitmap (`owner` array).
2. **`method_2_forbidden_chebyshev_ball`** — for every codeword `p` enumerate all
   `3^d - 1` offsets `delta in {-1,0,1}^d \ {0}` and confirm `p+delta mod 7` is not a
   codeword.

Continuous torus witnesses are validated with `fractions.Fraction` only. For
half-integer coordinates (`q=2`, all reverse-lifts) the validator uses the exact
isometry `d_T(x,y)=d_7(2x,2y)/2` and the same two integer checks; for general rationals
(e.g. the translated `d5` witness with denominator 14) it scales exactly to integers
`m=2qx in Z_{7q}^d` and checks the full pairwise minimum is `>= 2q = D`.

---

## 4. Exact test results (`tests.json`, deterministic run)

Top-level summary (identical values are in `tests.json.summary`):

| test block | exact result |
|---|---|
| 1-D floor lemma grid, denominators `<= 12` | `161` distinct rationals in `[0,7/2)`; `12,880` unordered pairs; `5,624` pairs with `d_T>=1` (incl. `139` tight pairs `d_T=1`); **0 violations** |
| curated boundary pairs | `19/19` pass (`all_ok=true`), incl. `x=0`, `1/2`, `3`, `5/2`, `7/4`, `41/12`, `3499/1000`, `349/100` |
| reverse-lift identity table | `49/49` exact (`d_T(a/2,b/2)=d_7(a,b)/2`), `all_ok=true` |
| reverse-lift section table | `7/7` exact (`floor(2*(a/2))=a`), `all_ok=true` |
| seeds reverse-lift → floor back | `5/5` pass; identical integer points in identical order and as sets; torus min `1`, discrete min `2`; two checks pass for every file |
| translations | `40/40` pass (`5` seeds x `8` translations); `0` collisions; all floor images distinct and independent (two checks); all isometry checks exact |
| perturbations | `all_ok=true` (details below) |
| negative CLI tests | `29/29` rejected with exact matched error and **no output file written** |
| positive CLI controls | `2/2` pass |
| **overall** | **`all_checks_passed=true`** |

### 4.1 Seeds (starting records, not new records)

`beats_baseline=false` for all five (exact integer test in `run_tests.py`). Every
reverse-lifted torus witness has exact minimum cyclic `L∞ = 1`; every floor back-lift is
identical to its seed and has minimum discrete cyclic `L∞ = 2`. The seed SHA-256 values
match the prefixes published in `seeds/README.md`.

| d | M | seed file (sha256 prefix) | reverse-lift torus sha256 | floor back-lift sha256 |
|---:|---:|---|---|---|
| 4 | 108 | `d4_M108.txt` (`fe438f33338f2401`) | `2ca92d808e2fd7462c0931e33f0f6d99d14f1aee784a5522565696be1f250852` | `4ac660410c7c97361aff803a8bd6e40577710f6ff525c91a513dd90c5cb3c07d` |
| 5 | 367 | `d5_M367.txt` (`d10f43a2b03eb020`) | `bedeefca56119a5f48f982b64d22dc188dfb822960df1d841e6a8c6e5f3f8470` | `d31779418d8bf7cb94069ec1834f14235d42664d841c5b71d04bd99432aefb92` |
| 6 | 1118 | `d6_M1118.txt` (`44dc88356a469f9d`) | `3f36c7a1b82ca86a2d9361ff4e86e6ecd6561c5fced1561b34be29994a40d095` | `acdb99fc99498349a90b49d2b2983d0834f676e20aee05969c1c82e6d74e3f15` |
| 7 | 3686 | `d7_M3686.txt` (`a03c223141d149a9`) | `5b210da4af6555ed014d0f0803041f3e554964928007a63869abb45fe7d50798` | `e7c5e5a5c5e3cd9cd14a00771cfef319573763bf4bde56589416bc2066e73e6d` |
| 8 | 12143 | `d8_M12143.txt` (`79e5decb5fe82755`) | `54889ff3c8fec7658b7dbfcc1e22b20314e07711f244cd95e7541bcd32ffd7c0` | `46014bf046535b341e9e2964189b2c01347c3030eb0c037b9230b705d69b44ae` |

Materialized witness files follow `WITNESS_FORMAT.md` and the
`<agent>-<kind>-d<D>-M<M>-v<k>.json` naming convention. Per-file full verification
reports are in `reports/reverselift-*.report.json` and `reports/floorback-*.report.json`.

Extra materialized non-half-integer rational example:
`lq-p3-w04-continuous_torus-d5-M367-v2.json` (translation `t=1/7`, coordinates
denominator 14, sha256 `3d37e0b4d580c5937b96f0d7f870393487c81c5526b015b6eb010b46522cb75c`)
→ floor lift `lq-p3-w04-discrete_z7-d5-M367-v3.json` (sha256
`5dad15be1f243ae797b912358ada4b6710fe561955da82ae0573ff0575ed7580`), equal to the d5
seed; report `reports/translated-d5-t1_7.report.json`.

### 4.2 Translations `t in [0,7/2)` (rotations preserve distances)

Tested `t in {1/2, 1/7, 7/4, 1/1000, 1/3, 5/7, 41/12, 3499/1000}` on the reverse-lift
of every seed (40 cases). Rotation is an exact isometry: all 49 pairs of the coordinate
value grid `{0,1/2,...,3}` retain their exact distances before/after (`isometry_bad_pair=null`).
For any reverse-lift point `x=z/2` and any `t in [0,7/2)`,

```
T((x+t) mod 7/2) = (z + floor(2t)) mod 7      (exact, for every z in Z_7),
```

so the floor image is always a cyclic coordinate shift of the original code by
`s = floor(2t) mod 7`, hence has the same size `M`, with `0` collisions, and is
independent (both exact checks pass, discrete min `2`). This is confirmed for all 40
cases: `floor_image_collisions=0`, `floor_image_equals_seed_shifted_by_s_mod7=true`,
`floor_image_injective=true`, `discrete_box_packing_passed=true`,
`discrete_forbidden_ball_passed=true`. Required values: `t=1/2` gives shift `1`;
`t=1/7` gives shift `0`; `t=7/4` gives shift `3`. **No collisions occurred for any
translated packing** — consistent with, and implied by, the theorem (any rotation of a
packing is again a packing, so `T` is injective on it). If a translated input were not a
valid packing the exact validator would reject it before applying `T`; no such case
arose here.

### 4.3 Perturbation / boundary stress tests (exact `Fraction`)

* **Tight grid `P = {0,1,2}^2`** in the 2-D torus: `M=9`, exact min torus distance `1`;
  `T(P)={0,2,4}^2`, distinct size 9, both exact checks pass, discrete min `2`.
* **Single-coordinate perturbations by `eps=1/1000`** (all `9 points x 2 coords x 2 signs = 36`):
  `12` feasible, `24` infeasible (each infeasible case has the exact violating pair and
  distance in `tests.json`; e.g. moving `(0,0)` coordinate 0 by `+1/1000` gives torus
  distance `999/1000` to `(1,0)`). Feasible cases include the **wrap boundary**
  `0 - 1/1000 -> 3499/1000` (four feasible single-coordinate cases) and the outer
  `2 + 1/1000 -> 2001/1000` cases; every feasible perturbation has a distinct floor
  image of size 9 and passes both discrete checks with min `2`. The four wrap cases
  change the floor image (`T(3499/1000)=6`), demonstrating boundary correctness near
  `x=0` / `x=7/2`.
* **Exact boundary sequence** moving coordinate 0 of point `(2,2)` to `2+delta`:

  | `delta` | new coord | feasible | exact min torus dist | `T` at moved point | floor changed |
  |---:|---|---|---:|---|---|
  | `1/1000` | `2001/1000` | true | `1` | `[4,4]` | false |
  | `1/4` | `9/4` | true | `1` | `[4,4]` | false |
  | `49/100` | `249/100` | true | `1` | `4` x-coord | false |
  | `1/2` | `5/2` | true | `1` | `[5,4]` | **true** (exact floor jump `2x=5`) |
  | `51/100` | `251/100` | false | `99/100` | — | — |
  | `1` | `3` | false | `1/2` | — | — |

  The packing wall is exactly `delta=1/2`: at `delta=1/2`, distance to coordinate `0`
  is `7/2-(2+1/2)=1`; for `delta>1/2` it is `<1`. `delta=1/2` is still feasible and its
  floor image changes to `(5,4)` yet remains a valid independent set (both checks pass,
  min `2`). All six cases match the expected feasibility/floor-jump flags.
* **1-D boundary family `{0, 1+delta, 5/2}`**:
  `delta=1/1000` feasible (min `1`, floor unchanged); `delta=1/2` feasible (min `1`,
  point `3/2`, floor changes `2 -> 3`, image `{0,3,5}` independent); `delta=51/100`
  infeasible (exact min `99/100`); `delta=-1/1000` infeasible (exact min `999/1000`).
  All four match expectations.
* Also covered by translations: `t=1/1000` (near `0`/small coords) and `t=3499/1000`
  (coordinates approaching `7/2` from below, shift `6`), all 40 exact.

### 4.4 Negative self-tests (all rejected) and positive controls

`29/29` negative tests rejected by the real CLIs with exit code `1`, `accepted:false`
in the report, the expected exact error substring, and **no output file created**:

* **torus -> discrete (16):** exact pair distance `99/100 < 1`; float `0.5`; float `1.0`;
  coordinate `"7/2"`; coordinate `"4"`; negative `"-1/2"`; duplicate points; `claimed_M`
  mismatch; wrong `kind`; decimal string `"0.5"`; exponent string `"1e-1"`; boolean;
  wrap-around pair `(0, 349/100)` distance `1/100`; half-integer conflict
  `(0,0),(1/2,1/2)` distance `1/2`; wrong point length; empty rational string.
* **discrete -> torus (13):** conflict `[[0,0],[1,1]]`; wrap conflict `[0],[6]`;
  conflict `[0],[1]`; float `0.0`; float `1.5`; coordinate `7`; negative `-1`;
  string `"1"`; boolean; duplicate; `claimed_M` mismatch; wrong `kind`; wrong point
  length.

Reported exact errors include the exact `Fraction` distance (e.g. `99/100`, `1/100`,
`1/2`) and the violating pair; float inputs are rejected at parse time before any
arithmetic. Positive controls `{0,1,5/2}` (torus) → `{0,2,5}` (discrete) and
`{0,2,5}` → `{0,1,5/2}` both pass with min distances `1` and `2`.

---

## 5. How this connects to the campaign / what it does and does not claim

* **Exact equivalence, not a new record.** This is the rational torus-cube blow-up
  theorem requested in Pod 3: it makes Pod 2 torus packings and Pod 1 discrete codes
  interchangeable **with no loss at any finite `d`**. Any exact rational torus witness
  of size `M` in dimension `d` can be lifted by `torus_to_discrete.py` to a certified
  `Z7^d` independent set of the same size (and conversely by `discrete_to_torus.py`),
  so `Theta(C7) >= M^{1/d}` is certified exactly once either side is verified.
* **Record status.** All seed witnesses and all lifted/translated witnesses here are
  `beats_baseline=false` (the seed sizes are below `B`). No lower-bound record is
  improved in this directory; the value is the exact equivalence theorem, the CLIs,
  and the 29 negative/2 positive CLI self-tests.
* **Closed buckets.** No upper-bound proposal is made. Closest buckets are 1
  (volume/nonnegative packing), 19 (2^d-cube hole counting) and 33 (continuous-torus
  rearrangement); this work is a constructive finite-`d` lower-bound lift equivalence,
  not a spectral/upper-bound engine, and revives none of the closed Buckets 1–37 or
  other closed lines. It avoids all closed upper-bound assumptions by proving an exact
  combinatorial isomorphism of the two packing problems.
* **Limitations.** The exact discrete bitmaps use `O(7^d)` bytes; the materialized
  witnesses here have `d <= 8` (`7^8 = 5,764,801`). The torus validator's general
  pairwise step is `O(M^2 d)` integer arithmetic (fine for the small non-half-integer
  translated `d5` witness); half-integer witnesses use the linear-size box/ball checks.
  No Lean formalization is included here (Pod 5 owns that); the proof above is written
  and checked exhaustively on the stated grids/boundaries and on all seeds.

---

## 6. File/hash manifest (top-level deliverables)

All paths below are relative to this directory. SHA-256 values for every materialized
witness are repeated in `tests.json.materialized_witnesses` and `submission.json.witnesses`.

```
exact_core.py
torus_to_discrete.py
discrete_to_torus.py
run_tests.py
run_tests.log
tests.json
README.md
submission.json
reports/                    (per-CLI exact verification reports)
fixtures/negative/          (29 intentional bad witnesses)
fixtures/positive/          (2 positive controls)
lq-p3-w04-{discrete_z7,continuous_torus}-d{4..8}-M{...}-v{1,2,3}.json  (17 witnesses)
```

Witness map (17 materialized files): for `d=4,5,6,7,8`, `v1` discrete is the seed copy,
`v1` continuous is the reverse lift, `v2` discrete is the floor back-lift; d5 additionally
has `continuous_torus-d5-M367-v2` (translation `t=1/7`) and `discrete_z7-d5-M367-v3`
(its floor lift).

Reproduce everything with the pinned command in §3; `run_tests.py` exits `0` iff
`tests.json.summary.all_checks_passed == true`.
