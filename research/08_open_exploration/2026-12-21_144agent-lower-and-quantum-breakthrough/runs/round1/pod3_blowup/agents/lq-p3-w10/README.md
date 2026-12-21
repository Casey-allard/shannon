# lq-p3-w10 — reconstruction and generalization of the Stage21C1 baseR5 `d=8 M=12143` lift

**Agent:** `lq-p3-w10` (Pod 3, direct worker)  
**Timeline:** tree `tree-cf3b9aaf4be9b9c1`, tasks `lq-pod3`, shared task `task-24`.  
**Write scope:** only this directory. All public sources below were read-only.
No subagents, no installs, no GPU, no git, no caches/binaries.

## 1. Exact reconstruction result (complete, verified)

Deterministic reconstruction from scratch from public sources:

* `ShannonC7/TandonDataLower.lean` — parsed the seven `Trie7 5` letter sets
  `tB5, tX05, tXV5, tXH5, tS5, tPH5, tPV5` (exact counts 359, 322, 19, 26,
  8, 8, 8).
* `research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json`
  — the 70-vertex `C5 ⊠ C7^3` catalyst (`h_counts=[28,5,10,22,5]`).

### BaseR5 zero-split `C5` fibres (`F(0..4)`)

| fibre `t` | letter block | trie source | size |
|---:|---|---|---:|
| 0 | `B` | `tB5` | 359 |
| 1 | `H` | `tPH5` | 8 |
| 2 | `A ∪ N` | `tXV5 ∪ tX05` | 341 |
| 3 | `D` | `tXH5` | 26 |
| 4 | `V` | `tPV5` | 8 |

Total 742 (`O = tS5`, size 8, is unused). The union
`{(t,v) : v ∈ F(t)}` is independent in `C5 ⊠ C7^5` (274,911 pair checks,
0 conflicts); the catalyst is independent in `C5 ⊠ C7^3` (2,415 pair checks,
0 conflicts).

### Lift rule (documented exactly)

For every catalyst point `(h, u)` with `h ∈ Z/5Z`, `u ∈ Z_7^3`, and every base
word `v ∈ F(τ(h))` where `τ(h) = 2h mod 5` (a complement isomorphism
`C5 → \overline{C5}`), emit the concatenation

```
(u_0, u_1, u_2, v_0, v_1, v_2, v_3, v_4) ∈ Z_7^8.
```

The first three coordinates are the catalyst's `C7^3` word; the last five are
the baseR5 word selected by the `C5`-fiber `τ(h)`.  Formula:
`28*359 + 5*341 + 10*8 + 22*8 + 5*26 = 10052+1705+80+176+130 = 12143`
(0 duplicate words).  Why independent: close catalyst `h,h'` → catalyst word
`u,u'` differs by cyclic distance `≥2` somewhere; far catalyst `h,h'` (±2) →
`τ(h),τ(h')` are close, so the cross-separated base fibres differ by cyclic
distance `≥2` somewhere.

### Comparison with the campaign seed `seeds/d8_M12143.txt`

| quantity | value |
|---|---:|
| reconstructed size / unique | 12,143 / 12,143 |
| seed size / unique | 12,143 / 12,143 |
| intersection | **12,143 / 12,143** |
| only reconstructed / only seed | 0 / 0 |
| exact set equality | **True** (also exact coordinate order, not only isometry) |
| canonical sorted-coordinate sha256 (both) | `98c7c85c01b72933481838960ce4be48f61afa77a283da6899d3dd088a21e18c` |
| seed file sha256 | `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59` |
| public catalyst sha256 | `175b5036d4592103d1ba687c9f267a6cd3ac4225d3a7fbca3cca5138b48f2b5a` |
| `TandonDataLower.lean` sha256 | `91ad6bfd48ba5682aa48b0ca40df1df62ec5bffa8921ae12e72754b55d069279` |
| reconstructed witness JSON sha256 | `771c4f17657586411f46c07847a85f2b179c36709a6d5dc65e48efc55e9aa0cd` |

### Two independent exact independence checks (both PASS, 0 conflicts)

1. **Big-integer bitset closed-neighbourhood check** — all points are bits of
   one Python int in base 7; for every `δ ∈ {-1,0,1}^8` (6,561 including
   zero; 6,560 nonzero translations, exact bit rotations with digit masks)
   the translated bitset is disjoint from the occupied bitset. 73,720,153
   pairs implicitly covered; **56.33 s**.
2. **Direct cyclic-coordinate Chebyshev all-pairs loop** — independent numpy
   chunked loop checking every pair for all-coordinate cyclic distance `≤1`;
   73,720,153 pairs checked, 0 conflicts; **15.64 s**.

Exact baseline relation: `12143 * 10^128 < 32588407547461085^8`, so the
reconstruction does **not** beat the certified baseline
`3.2588407547461085`; the `d=8` threshold is `M ≥ 12721` (gap 578). It is the
reconstructed starting seed only, not a new record.

## 2. Reusable exact engine

`stage21_lift.py` (all exact integer arithmetic; numpy only for pairwise
checks):

* `parse_trie7_lean` / `load_baseR5` — parse public Lean tries and form
  zero-split fibres, with count assertions and source SHA-256;
* `check_independent_z7`, `check_independent_c5_c7k` — exact pair checks;
* `fiber_separation_matrix`, `check_lift_block_lemma`,
  `check_lift_independence_criterion` — exact sufficiency / necessary-and-
  sufficient lift independence criteria;
* `lift_catalyst(catalyst, fibres, tau, base_dim)` — parameterized lift;
* `verify_bitset_closed_nbr`, `verify_direct_chebyshev`,
  `verify_two_methods` — the two materialized-witness exact checks;
* `beats_baseline_exact`, `baseline_gap_exact` — exact big-integer baseline
  comparison;
* WITNESS_FORMAT writer/reader and canonical SHA-256 helpers.

## 3. Generalization search and exact limits

Run `generalization_search.py` (2.3 s), full details in
`generalization_report.json` / `generalization_output.txt`:

### 3.1 `τ` sweep (265 valid homomorphisms)

Enumerated all `5^5 = 3,125` functions `τ: Z5 → Z5`; `265` map far pairs
(cyclic distance 2) to close pairs.  Testing the exact lift-independence
criterion on each of the four public catalysts leaves **exactly the same 10
valid `τ`**, all bijections; all other `255` non-bijective maps fail the exact
criterion (e.g. constant `τ≡0` gives 24,053 unique words but conflicting
pairs).  Best sizes over all valid `τ`:

| catalyst | best size | best `τ` (h=0..4) |
|---|---:|---|
| 70v `C5⊠C7^3` | 12,143 | `(0,2,4,1,3)` = 2h, and `(0,3,1,4,2)` = 3h |
| 221v `C5⊠C7^4` | 39,676 | 2h / 3h |
| 222v `C5⊠C7^4` | 39,684 | 2h / 3h |
| baseR5 742v `C5⊠C7^5` | 134,753 | 2h / 3h |

No `τ` variation yields a larger lift.

### 3.2 Whole-letter fibre-assignment sweep (4,656 valid assignments)

Parsed `Letter.sep` from `ShannonC7/LayeredSubstLower.lean`, enumerated all
`6^7` assignments of the seven baseR5 letters to the five `C5` fibres or
unused (`4,656` valid).  For each of the four catalysts the maximum is attained
by **4 tied assignments** (all include the Stage21C1 assignment
`B→0,N→2,A→2,D→3,O unused,H→1,V→4`): the tied maximizers produce weight
profiles `[359,8,341,26,8]` or `[359,8,26,341,8]` (the adjacent swap
`A↔D`/`H↔V` is a symmetry for the symmetric catalyst counts).  Max values are
12,143 / 39,676 / 39,684 / 134,753; second-best values 12,111 / 39,636 /
39,636 / 134,689.  Thus no whole-letter 5-fibre reassignment improves these
lifts.

### 3.3 Public / product lifts in dimensions 8..12 vs certified baseline

| dimension | construction | size | threshold M | beats baseline? | gap |
|---:|---|---:|---:|---|---:|
| 8 | reconstructed 70v catalyst | 12,143 | 12,721 | **no** | 578 |
| 9 | public Stage21C1 221v catalyst | 39,676 | 41,455 | **no** | 1,779 |
| 9 | public Stage21C2 222v catalyst | 39,684 | 41,455 | **no** | 1,771 |
| 10 | catalyst = baseR5 itself (742v) | 134,753 | 135,093 | **no** | 340 |
| 11 | product catalyst `baseR5 × A1` (A1={0,2,4}⊂C7) | 404,259 | 440,246 | **no** | 35,987 |
| 12 | product catalyst `baseR5 × A2` (explicit 10-set in C7²) | 1,347,530 | 1,468,689 | **no** | 87,159 |

`A2 = [(0,4),(1,2),(2,0),(2,5),(3,3),(4,1),(4,5),(5,3),(6,1),(6,6)]` was
verified independent in `C7^2` (10 points).  d11/d12 sizes are
`134,753×3` and `134,753×10`.  Public d9/d10 lifts are verified by the exact
catalyst-independence + baseR5 block criterion; the d8 reconstruction has the
additional full two-method materialized checks above.  **No new lift beats the
certified baseline in dimensions 8..12.**

### 3.4 Exact kill: baseR5 lifts cannot beat the baseline in d=8

For any independent catalyst `U ⊂ C5 ⊠ C7^k` with fibre counts
`c_h=|U_h|`, the baseR5 (`τ=2h`) lift has size

```
W(U) = 359 c0 + 341 c1 + 8 c2 + 8 c3 + 26 c4
     = 367 α_k + 8(α_k - c0) - 341 d01 - 26 d04 - 8 d23 ≤ 375 α_k,
```

where `α_k=α(C7^k)`, `d01=α_k-(c0+c1)`, `d04=α_k-(c0+c4)`,
`d23=α_k-(c2+c3)` are all `≥0` (projection of adjacent-fibre unions is an
independent set in `C7^k`).  A sharper count LP uses `c_h+c_{h+1} ≤ α_k`:
its optimum is `371 α_k` with exact dual certificate edge multipliers
`(337,4,4,4,22)` on the five cycle edges (covers weights exactly:
`22+337=359, 337+4=341, 4+4=8, 4+4=8, 4+22=26`).

With exact `α(C7^3)=33` (pure Lean `ShannonC7/AlphaC7Cube.lean`):
`W ≤ 371·33 = 12,243 < 12,721` (and `375·33=12,375 < 12,721`).  Hence
**no baseR5 lift in dimension 8 can beat the certified baseline, for any
catalyst**.  For d≥9 the same count LP with public Lean bounds
`α(C7^4)≤114` gives `371·114=42,294 > 41,455`, and `α(C7^5)≤399` gives
`371·399=148,029 > 135,093`, so the simple count bound does not kill those
dimensions; best constructed lifts are 39,684 (d9), 134,753 (d10), 404,259
(d11), 1,347,530 (d12), all below their thresholds.  Honest blocker: a
stronger catalyst bound / better catalyst search for d9–d12 is required to
decide whether any baseR5 lift there could beat the baseline.

## 4. Commands and artifacts

Run with the pinned interpreter:

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w10
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error stage21_lift.py selftest
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error reconstruct_d8.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error generalization_search.py
```

Exact SHA-256 of all delivered files:

```
1b1647f0c360509020349f22aaf3c13215e077f1b8f1c2097d7db2c1abbe95f7  catalyst_c5_c7d3_M70.json
f97b3ca089f6913bd942bdc94fa80dcbea78b691ae4b1f3b8c52156186816f1c  generalization_output.txt
2f6720d4a93b8f893b3adc8dbd3211cf1ca1faba96bc343b339598ea4b2b9067  generalization_report.json
ee776f625d46cc79a4fe3b4690fff797463fa22fc98df7fc06b6f35d5fee457f  generalization_search.py
771c4f17657586411f46c07847a85f2b179c36709a6d5dc65e48efc55e9aa0cd  lq-p3-w10-discrete_z7-d8-M12143-v1.json
e679408da42891ce11ddac8ae72b98ae20baad52464c9cbe7880dd2f1cdff9d7  reconstruct_d8.py
392fdee0b1bb50d062a4eea9278aea7a3b2bfe55a69f2aa26543ba328168bfcb  reconstruct_d8_output.txt
236c9c190e29dbad633dcdb4f2170cfbc464a961613e4feea6aa7f0c36ec44a3  reconstruction_report.json
3dee49b2e767cbd1f6630a7b52b1ec518b2c16ae3a3474c7170fb9b0c5f4b481  stage21_lift.py
```

(`README.md` and `submission.json` hashes cannot be embedded in themselves;
scripts/reports/witness hashes are frozen above and the frozen artifact hashes
are also embedded in `submission.json`.)

Deliverables in this directory:

* `stage21_lift.py` — reusable exact lift/verification engine.
* `reconstruct_d8.py`, `reconstruct_d8_output.txt`,
  `reconstruction_report.json` — deterministic reconstruction, captured output,
  hashes and verification timings.
* `generalization_search.py`, `generalization_output.txt`,
  `generalization_report.json` — τ / fibre / catalyst sweep and exact limits.
* `catalyst_c5_c7d3_M70.json` — normalized local copy of the public 70v
  catalyst (source hash recorded in reports).
* `lq-p3-w10-discrete_z7-d8-M12143-v1.json` — materialized WITNESS_FORMAT
  witness (exact reconstruction of the starting seed; does not beat baseline).
* `submission.json` — campaign submission record.
