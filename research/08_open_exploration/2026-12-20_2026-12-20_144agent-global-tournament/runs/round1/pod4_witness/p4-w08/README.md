# p4-w08 — Nesting / overlap / symmetry diagnostics among the d=6,7,8 record codes

**Agent:** `p4-w08` (Pod 4, `pod4_witness`)  
**Status:** `computer-assisted (exact arithmetic)`  
**Scope:** exact finite-record diagnostics only; no asymptotic upper bound, no gate candidate.

Artifacts in this directory:

- `script.py` — standalone deterministic script (stdlib + numpy + scipy), sha256 `2fc1a858dd2866cd84ceff19e67a93d638ea0d14dfcf545acffec3dbc91500b4`
- `output.json` — machine-readable result (identical to `captured_output.txt`), sha256 `c040b13b0e402c44e3a83441a600371d71ccc60a2178888eb521a43562c5808b`
- `captured_output.txt` — exact stdout capture of `script.py`
- `progress.log` — stderr progress log of the final run (auxiliary)
- `witnesses/` — verbatim copies of the seven staged witness files used (sha256 below)
- `submission.json` — evidence-contract metadata

Reproduce:

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4-w08
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py \
    > captured_output.txt 2> progress.log
cp captured_output.txt output.json
```

Final run completed in about 437 s wall time on the shared machine (CPU only), exit 0,
no `__pycache__`/`.pyc` written. All work is inside this `p4-w08/` directory; no protected
path or other pod's files were read or modified.

---

## 1. Inputs and exact zero-conflict verification

Each record was parsed from its local copy in `witnesses/`, hashed, checked for duplicate /
out-of-range / wrong-arity lines, and verified with `exact_zero_conflict_verify`: Python
arbitrary-precision integer bit masks `B[j][a]` over vertices, with
`AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1])` giving all vertices equal-or-adjacent to `u`
in every coordinate.

| key | d | M | rate M^(1/d) | conflicting pairs | duplicates / out-of-range | sha256 |
|---|---:|---:|---:|---:|---:|---|
| `d6_1109` | 6 | 1109 | 3.217278013254208 | 0 | 0 / 0 | `57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714` |
| `d7_3686` | 7 | 3686 | 3.2322720320894334 | 0 | 0 / 0 | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` |
| `d7_3670` | 7 | 3670 | 3.2302639388852024 | 0 | 0 / 0 | `49882cd1b4a7c0a50b216db112e5cd0db5a0c6546e0202c48244719bfe2cff54` |
| `d8_12143` | 8 | 12143 | 3.2399682127669966 | 0 | 0 / 0 | `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59` |
| `d8_12119` | 8 | 12119 | 3.2391670664444128 | 0 | 0 / 0 | `309ed5c74d8652c5a42f2bab4c90e455d449eb1f3f15bf7772ea07dd99f9c1fe` |
| `d8_12111` | 8 | 12111 | 3.2388997091597522 | 0 | 0 / 0 | `48285d23a642ab416863cdc952bc5c310ce21814c9df38c6b381ba11a3e8a3b7` |
| `d8_10633` | 8 | 10633 | 3.1866324677384887 | 0 | 0 / 0 | `8b7e0a13868f065260fcbe9ac6d18c64986e728026f478530f2239c0dda6e2c0` |

All seven records **pass** the exact zero-conflict check (`conflicting_pairs = 0`).
The local copies are byte-identical to `../data/` (same sha256 values recorded there).

---

## 2. (a) Exact same-dimension intersections

All counts are exact set computations. "random ratio" = observed intersection / (|A||B|/7^d).

| pair | |A| | |B| | intersection | union | Jaccard | expected random | random ratio | A⊆B / B⊆A |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| d7: 3686 vs 3670 | 3686 | 3670 | **37** | 7319 | 0.005055335 | 16.43 | 2.253 | false / false |
| d8: 12143 vs 12119 | 12143 | 12119 | **17** | 24245 | 0.000701176 | 25.53 | 0.666 | false / false |
| d8: 12143 vs 12111 | 12143 | 12111 | **31** | 24223 | 0.001279775 | 25.51 | 1.215 | false / false |
| d8: 12143 vs 10633 | 12143 | 10633 | **25** | 22751 | 0.001098853 | 22.40 | 1.116 | false / false |
| d8: 12119 vs 12111 | 12119 | 12111 | **31** | 24199 | 0.001281045 | 25.46 | 1.218 | false / false |
| d8: 12119 vs 10633 | 12119 | 10633 | **19** | 22733 | 0.000835789 | 22.35 | 0.850 | false / false |
| d8: 12111 vs 10633 | 12111 | 10633 | **21** | 22723 | 0.000924174 | 22.34 | 0.940 | false / false |

There is **no raw set containment** in either direction for any same-d pair. Raw overlaps at
d=8 are all at or below ~1.2× the random expectation (intersections 17–31 out of >10,600);
the d=7 pair has 37 common vertices (2.25× random, still only 1.0% of either record).

---

## 3. (c) Same-dimension unions: exact cross-conflict counts

Both input records are independently verified zero-conflict, so the union `A ∪ B` is
independent **iff** there are zero cross-conflicts between `A` and `B`. Cross-conflict
pairs are exact bit-mask counts of unordered pairs `{u,v}`, `u ∈ A`, `v ∈ B`, `u ≠ v`, with
all coordinate differences in `{6,0,1} mod 7` (identical common vertices are excluded, not
counted as conflicts). The count is computed in both directions and asserted equal.

| pair | union size | cross-conflict pairs | A vertices with ≥1 conflict | B vertices with ≥1 conflict | union independent? |
|---|---:|---:|---:|---:|---|
| d7: 3686 ∪ 3670 | 7319 | **33,295** | 3649 / 3686 | 3633 / 3670 | **false** |
| d8: 12143 ∪ 12119 | 24245 | **167,513** | 12126 / 12143 | 12102 / 12119 | **false** |
| d8: 12143 ∪ 12111 | 24223 | **168,470** | 12112 / 12143 | 12080 / 12111 | **false** |
| d8: 12143 ∪ 10633 | 22751 | **144,932** | 12118 / 12143 | 10608 / 10633 | **false** |
| d8: 12119 ∪ 12111 | 24199 | **164,818** | 12088 / 12119 | 12080 / 12111 | **false** |
| d8: 12119 ∪ 10633 | 22733 | **145,875** | 12100 / 12119 | 10614 / 10633 | **false** |
| d8: 12111 ∪ 10633 | 22723 | **146,631** | 12090 / 12111 | 10612 / 10633 | **false** |

**No same-d union is independent.** Every union has between 144,932 and 168,470 cross-conflicts
at d=8 (33,295 at d=7); nearly every vertex of each record participates in at least one
conflict with the other record. Therefore **no new record was found** (`new_witnesses: []`)
and no witness file was written. (The script would have written and re-verified a
`new_witness_d*_M*.txt` had any union been independent and larger than all inputs.)

---

## 4. (d) Exact symmetry / stabilizer results

Groups tested exactly (no sampling):

- **T**: translations `x → x + t`, `t ∈ Z_7^d`. Any stabilizer must send the fixed anchor
  `i0 = I[0]` into `I`, so `t = j − i0` for `j ∈ I`; all `|I|` distinct candidates were
  tested with exact membership confirmation. The found set was checked to be an
  `F_7`-subspace of size `7^rank`.
- **D_d**: coordinate-position dihedral group (order `2d`): all cyclic shifts
  `perm[j]=(j+r) mod d` and reversals `perm[j]=(r−j) mod d`, no value sign change.
- **D_d × global negation** (order `4d`): also `x → −x` in every coordinate.
- **Signed dihedral** `(Z_2)^d ⋊ D_d` (order `2^d·2d`): all `x_j → s_j x_{perm[j]} mod 7`,
  `s_j ∈ {+1,−1}`; includes arbitrary per-coordinate value negations.

| record | M | translation stab. | D_d stab. | D_d × global-neg stab. | signed-dihedral stab. |
|---|---:|---:|---:|---:|---:|
| `d6_1109` | 1109 | 1 | 1 / 12 | 1 / 24 | 1 / 768 |
| `d7_3686` | 3686 | 1 | 1 / 14 | 1 / 28 | 1 / 1792 |
| `d7_3670` | 3670 | 1 | 1 / 14 | 1 / 28 | 1 / 1792 |
| `d8_12143` | 12143 | 1 | 1 / 16 | 1 / 32 | 1 / 4096 |
| `d8_12119` | 12119 | 1 | 1 / 16 | 1 / 32 | 1 / 4096 |
| `d8_12111` | 12111 | 1 | 1 / 16 | 1 / 32 | 1 / 4096 |
| `d8_10633` | 10633 | **49 = 7²** | 1 / 16 | 1 / 32 | 1 / 4096 |

- For six of the seven records, the only translation stabilizer is `t = 0`; for all seven,
  the only coordinate-group stabilizer is the identity (rotation `r=0`, all signs `+1`).
- `d8_10633` has an exact translation stabilizer of order **49 = 7²** (F_7-rank 2), with
  normalized basis `[[0,1,0,3,0,0,0,4], [0,0,0,1,0,1,0,5]]`; all 49 elements are listed in
  `output.json` (`symmetry.d8_10633.translation_stabilizer.all_elements`).
- Because `T` is normal, the number of affine maps `x → g(x) + t` (`g` in a coordinate group)
  fixing a record is `|Stab_T| · |Stab_g|`: this is 49 for `d8_10633` under each of the
  dihedral / signed-dihedral groups, and 1 for the other six records.
- No record has any nontrivial coordinate permutation/reversal, global negation, or signed
  dihedral symmetry.

---

## 5. (b) Alignment by translations and coordinate symmetries

Two exact search scopes were run (no sampling in either):

- **Scope A — full translation correlations over all `7^d` shifts.**
  For every same-d unordered pair `(A,B)` (6 d8 pairs + 1 d7 pair) and every `g` in
  `D_d × {global +1, global −1}` (order `4d`: 32 for d8, 28 for d7), the complete overlap
  function `t ↦ |(gA + t) ∩ B|` over all `7^d` translations was computed with double-precision
  FFT correlation. For every inverse FFT array the script asserts
  `max |value − nearest integer| < 1e-4`, imag part `< 1e-4`, and the exact integer sum rule
  `Σ_t corr(t) = |A||B|`; every reported maximum, argmax shift and shift-0 value is
  re-checked by direct integer membership lookup. (An embedded d=3 self-test also compares
  40 FFT overlaps to brute force.) This is an exhaustive enumeration with certified integer
  rounding; the script labels these rows accordingly.
- **Scope B — exhaustive anchored containment over the full signed-dihedral group.**
  For every `g` in `(Z_2)^d ⋊ D_d` (order 1792 at d7, 4096 at d8), we test whether some
  translation has `g(smaller) + t ⊆ larger`. Candidate translations are exactly
  `t = j − g(smaller)[0]` for all `j ∈ larger` (`|larger|` distinct candidates; every
  containment must map the anchor into `larger`); each candidate is checked with exact
  vectorized membership tests. Sizes differ in every pair, so the smaller→larger direction
  is the only possible containment direction. All transforms were tested, none found.

Notation: `raw t=0` is the unaligned intersection from §2. `id max` is the maximum over all
translations with no coordinate symmetry; `full max` is the maximum over all `g` in Scope A
and all translations. Shift vectors are `t` added after applying `g` (`g(x)_j = s_j x_{perm[j]}`).

| pair (A vs B) | raw t=0 | id-translation max | id shift(s) | full-group max | best g (class, perm) | best shift `t` | full max / random mean | Scope-A containment |
|---|---:|---:|---|---:|---|---|---:|---|
| d7: 3686 vs 3670 | 37 | **550** | `[0,0,0,0,0,0,4]`, `[6,0,6,2,0,0,4]` | **550** | rotation r=0, `[0,1,2,3,4,5,6]` | `[0,0,0,0,0,0,4]` | 33.48× | none |
| d8: 12143 vs 12119 | 17 | **638** | `[4,1,6,6,0,2,5,6]` | **690** | global-neg reflection r=2, `[2,1,0,7,6,5,4,3]` | `[5,4,6,3,1,5,3,3]` | 27.0× | none |
| d8: 12143 vs 12111 | 31 | **60** | `[0,2,3,1,1,1,2,1]`, `[6,4,4,2,5,1,2,1]` | **1269** | rotation r=3, `[3,4,5,6,7,0,1,2]` | `[0,0,0,0,0,1,3,2]` | 49.7× | none |
| d8: 12143 vs 10633 | 25 | **50** (49 shifts) | `[0,0,3,0,3,3,5,3]` | **71** | reflection r=2, `[2,1,0,7,6,5,4,3]` | `[6,0,2,0,3,0,5,6]` | 3.17× | none |
| d8: 12119 vs 12111 | 31 | **79** | `[6,6,2,0,3,1,3,1]` | **1750** | reflection r=7, `[7,6,5,4,3,2,1,0]` | `[1,2,5,0,1,4,5,4]` | 68.7× | none |
| d8: 12119 vs 10633 | 19 | **52** (98 shifts) | `[0,0,2,0,2,0,6,0]` | **55** | rotation r=2, `[2,3,4,5,6,7,0,1]` | `[3,0,3,0,4,6,4,4]` | 2.46× | none |
| d8: 12111 vs 10633 | 21 | **44** (49 shifts) | `[3,0,3,0,5,1,0,1]` | **68** | reflection r=7, `[7,6,5,4,3,2,1,0]` | `[5,0,6,0,4,4,0,4]` | 3.04× | none |

Additional exact details in `output.json`:

- d7 pair: the 550 overlap is attained by exactly 2 translations; full-group maximum equals
  the dihedral-only maximum (550) and the global-negated maximum (550). Raw shift-0 maximum
  over all `g` is 37.
- d8 12143 vs 12119: dihedral-only max 638, global-negated max **690**; raw shift-0 max over
  `g` is 38.
- d8 12143 vs 12111: dihedral-only max **1269**, global-negated max 1200; raw shift-0 max
  over `g` is 243 (a non-identity coordinate rotation aligns 243 vertices even at zero shift).
- d8 12143 vs 10633: dihedral-only max 71, global-negated max 71; raw shift-0 max 39.
- d8 12119 vs 12111: dihedral-only max **1750** (reflection r=7), global-negated max 1546;
  raw shift-0 max 52.
- d8 12119 vs 10633: dihedral-only max 55, global-negated max 53; raw shift-0 max 31.
- d8 12111 vs 10633: dihedral-only max 68, global-negated max 65; raw shift-0 max 35.

**No containment of a transform of one record in another was found in Scope A**
(all full-group maxima are far below `min(|A|,|B|)`), nor in Scope B over the larger signed
dihedral group: all d7 1792 transforms and all d8 4096 transforms per pair were exhausted
with `containment_found = false`. Equivalently, no pair of records is nested up to
translation or any coordinate shift/reversal/sign change.

---

## 6. Does 3686 extend 3670? (exact verdict)

**No.** Exact results:

- Raw: `|3686 ∩ 3670| = 37` (1.00% of 3686, 1.01% of 3670; Jaccard 0.005055; 2.25× the
  random expectation 16.43). Neither is a subset of the other.
- After any translation: max overlap is **550**, attained at shifts `[0,0,0,0,0,0,4]` and
  `[6,0,6,2,0,0,4]` (33.48× the random mean 16.43); that is 14.9% of 3686 / 15.0% of 3670,
  far short of containment of 3670 (which would require overlap 3670).
- After any coordinate dihedral/generalized-negation transform and translation: max overlap
  is still **550** (Scope A); full signed-dihedral anchored search (1792 transforms) finds
  no containment either.

So 3686 is **not an extension** of 3670: it shares only 37 vertices raw, and the best
translated alignment (550 common vertices) still covers only ~15% of 3670. The two records
are "disjoint-ish" raw but not independent of each other: their union has 33,295 exact
cross-conflicts. There is a genuine partial translated alignment (33× random) worth noting
for provenance, but no nesting and no near-complete alignment.

---

## 7. What is exact, what is FFT-computed, what failed

- **Exact integer arithmetic (no sampling):** all seven zero-conflict verifications; all
  intersection/union/Jaccard/symmetric-difference counts; all cross-conflict counts
  (computed in both directions, equal); all translation stabilizer sizes and 10633's
  49-element translation subgroup/basis; all dihedral, dihedral×negation and signed-dihedral
  stabilizer sizes; all Scope-B containment checks (exhaustive anchored integer membership).
- **FFT-assisted exact enumeration (Scope A):** full `7^d` translation overlap arrays are
  computed via double-precision FFT and certified by (i) rounding residual `< 1e-4` for every
  inverse array, (ii) exact sum rule `Σ_t corr(t)=|A||B|`, (iii) direct integer re-check of
  every reported maximum/argmax/zero-shift value. These are recorded under status
  `computer-assisted (exact arithmetic)`; no numerical approximation is used for any
  reported verdict.
- **Killed / negative findings:** no same-d union is independent (all have ≥33,295
  cross-conflicts at d7 and ≥144,932 at d8) and **no new larger record was obtained**; no
  pair is contained in another raw, by translation, or by any signed-dihedral coordinate
  transform; no record except `d8_10633` (translation stabilizer 49) has any nontrivial
  translation or coordinate-permutation/sign symmetry; 3686 does not extend 3670.
- **Not tested / loose ends:** only the seven staged records were analyzed; no other d6/d7/d8
  witnesses; full symmetric group `S_d` coordinate permutations (beyond the dihedral
  subgroup) and arbitrary nonlinear coordinate maps were not enumerated. Cross-dimension
  literal set operations are undefined (different lattices); symmetry/alignment results are
  reported per dimension and summarized uniformly. No gate candidate is claimed:
  `is_candidate=false`, `gate_passed=false`.

Closed-bucket check: this is finite-record diagnostic work closest in topic to
Buckets 18/20/25–27 (record-code/Fourier/optimal-face diagnostics), but it proposes no
upper-bound mechanism, relaxation, tensor/entropy functional, or candidate; it only records
exact set/symmetry facts about existing record codes.
