# p4-w09 — Deconstruction and provenance of the d=8 records

**Pod:** `pod4_witness` (Round 1) · **Status:** `computer-assisted (exact arithmetic)`
**Scope:** read-only inspection of Lean sources and witnesses; all graph
checks use an independent exact bitmask verifier (Python big-int arithmetic,
no floats in conflict tests). No asymptotic upper bound is claimed.

## Deliverables

- `script.py` — standalone stdlib-only script; recomputes everything and
  prints one JSON object to stdout.
- `output.json` = `captured_output.txt` — exact captured run output.
- `regenerated_witness_12143.txt`, `regenerated_pow8lower_12119_blockunion.txt`,
  `regenerated_baseR5_742.txt` — independently regenerated witnesses.
- `submission.json` — machine-readable submission.

Reproduce (from this directory):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
```

Exit code 0 and all `checks` true (the `12127_explicit_coords_in_repo` entry is
an informational `false`).

## 1. baseR5 tries and the 742-vertex `C5 ⊠ C7^5` embedding

Parsed `tB5, tS5, tPH5, tPV5, tX05, tXH5, tXV5` directly from
`ShannonC7/TandonDataLower.lean` (lines 13–19). Parsed cardinalities:

| trie | tB5 | tPH5 | tPV5 | tXH5 | tXV5 | tX05 | tS5 |
|---|---|---|---|---|---|---|---|
| card | 359 | 8 | 8 | 26 | 19 | 322 | 8 |

These match the Lean `rfl` card theorems (`tB5_card = 359`, etc.). The
zero-split `baseR5` fibers of `Stage21Records.baseR5Fibers` / `c5_baseR5_het_lift`
(identified via `baseR5_P_eq` in `TandonLower.lean`) are

```
F0 = tB5  (B) = 359
F1 = tPH5 (H) = 8
F2 = tXV5 ∪ tX05 (A ∪ N) = 19 + 322 = 341   (disjoint union)
F3 = tXH5 (D) = 26
F4 = tPV5 (V) = 8
```

So the fiber-size vector is `[359, 8, 341, 26, 8]` (sum 742; the unused letter
`O = tS5` has size 8). As vertices `(h, v) ∈ Z5 × Z7^5` with moduli
`[5,7,7,7,7,7]` (close in every coordinate), the 742-vertex set has
**0 conflicting pairs out of C(742,2) = 274,911**, `unique = 742`,
out-of-range 0. Per-fiber internal conflicts are 0 for all 5 fibers and
cross-conflicts are 0 for every C5-adjacent fiber pair `0-1,1-2,2-3,3-4,4-0`.

**Overlap note (not a conflict):** the coordinate 5-tuple sets of F0 and F2
share 32 elements. Fiber labels 0 and 2 are non-adjacent in C5 (difference 2),
so `(0,v)` and `(2,v)` are distinct non-conflicting vertices of `C5 ⊠ C7^5`.
This is exactly the allowed situation; no C5-adjacent fibers overlap. The
embedded vertex count is 742 (pairs `(h,v)` are distinct because `h` differs).

## 2. The 70-vertex catalyst in `C5 ⊠ C7^3`

The catalyst was parsed independently from both
`research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json`
and the five `private def w8F0..w8F4 : List Vec3N` lists in
`ShannonC7/Stage21Records.lean` (lines 2486–2506).

- 70 vertices, all distinct, h-counts **`[28, 5, 10, 22, 5]`** for h = 0..4;
  the JSON vertices equal the union of the Lean `w8F` lists as sets.
- Exact check in `C5 ⊠ C7^3` (moduli `[5,7,7,7]`): **0 conflicts out of
  C(70,2) = 2,415 pairs**; per-h internal conflicts and adjacent-h
  cross-conflicts are all 0.

## 3. Independent lift `τ(h) = 2h mod 5` and 12143 verification

Using only the parsed `TandonDataLower` fibers and the catalyst vertices, the
lift `(h,u) ↦ (u, v)` for `v ∈ F_{τ(h)}` was constructed in order:

`τ: 0→0, 1→2, 2→4, 3→1, 4→3`.

| h | catalyst count | τ(h) | base fiber size | product |
|---|---|---|---|---|
| 0 | 28 | 0 | 359 | 10052 |
| 1 | 5 | 2 | 341 | 1705 |
| 2 | 10 | 4 | 8 | 80 |
| 3 | 22 | 1 | 8 | 176 |
| 4 | 5 | 3 | 26 | 130 |
| **total** | **70** | | | **12143** |

- My regenerated list has **12143 unique** tuples and equals
  `data/d8_stage21_12143.txt` **row-for-row** (and as a set).
- Exact check on the staged coordinates (8 coordinates mod 7):
  `parsed_lines = 12143`, `unique = 12143`, duplicates = 0,
  out-of-range = 0, **conflicting_pairs = 0 out of 73,720,153 pairs**,
  rate `12143^(1/8) = 3.2399682127669966`, sha256
  `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59`.
- The independently regenerated file `regenerated_witness_12143.txt` also
  has 0 conflicts (sha256 `a552ef753a67bcfe447c1c36c2a2e86574f69490517763282ea6935969949baa`).

## 4. Arithmetic of the heterogeneous lift

```
28*359 + 5*341 + 10*8 + 22*8 + 5*26
= 10052 + 1705 + 80 + 176 + 130
= 12143.   ✓
```

This agrees with the `change ... at hlift` computation in
`Stage21Records.lean` (lines ~2560–2564): `359*|w8F0| + 341*|w8F1| +
8*|w8F2| + 8*|w8F3| + 26*|w8F4| = 12143`.

**Ordering note:** in catalyst h-order the coefficient vector is
`[359, 341, 8, 8, 26]` (because τ maps h=0..4 to fibers 0,2,4,1,3). The
witness JSON metadata field `baseR5_lift_formula` writes both the h-order
terms `28*359 + 5*341 + 10*8 + 22*8 + 5*26` and the fiber-index-order bracket
`[359,8,341,26,8]`; those are the same vector under the τ permutation, not a
contradiction. Grouped by base fiber: `359*28 + 8*22 + 341*5 + 26*5 + 8*10 = 12143`.

## 5. `Pow8Lower.lean` block-union arithmetic (`12119`)

Parsed all 14 gadget tries directly from `ShannonC7/Pow8Lower.lean`
(`g5_B..g5_V` lines 395–401, `g3_B..g3_V` lines 423–429):

- `g5Tries` cards = **`[359, 322, 19, 26, 8, 8, 8]`** (B,N,A,D,O,H,V)
- `g3Tries` cards = **`[31, 29, 1, 2, 2, 2, 2]`**
- `chosenBlocks8` = **`[(0,0),(1,5),(2,5),(3,6),(5,3),(6,1),(6,2)]`**

Term products (g3 × g5):

```
31*359, 29*8, 1*8, 2*8, 2*26, 2*322, 2*19
= 11129 + 232 + 8 + 16 + 52 + 644 + 38 = 12119.   ✓
```

This reproduces Lean's `chosenBlocks8_sum : ... = 12119 := rfl` (line 456) and
the theorem `alpha_c7_pow8_ge_12119` (line 459).

I also **regenerated the full resulting `C7^8` independent set** from the
parsed tries (points `(u3,v5)` for the seven blocks): 12119 vertices,
`unique = 12119`, **0 conflicts out of 73,429,021 pairs** (file
`regenerated_pow8lower_12119_blockunion.txt`, sha256
`75fc91a15fca950fdbfe8486977d66fcecc0d9a3be822362f9b91bc43a7848e6`).

The staged `data/d8_venn_12119.txt` is a **different** valid 12119-vertex
witness (extracted from
`research/04_specialized_attacks/stage25_theta_c7/primal/d8_venn_v2x4_12119.json`,
matched ordered to its `vertices` list; sha256
`309ed5c74d8652c5a42f2bab4c90e455d449eb1f3f15bf7772ea07dd99f9c1fe`;
0 conflicts out of 73,429,021 pairs, rate 3.2391670664444128). The two
12119-vertex sets intersect in only 8 points: both are genuine independent
sets of size 12119.

## 6. Search for the claimed `12127` record coordinates

**Result: no explicit 12127 coordinates exist in the repository; only prose
and metadata.**

- `previous_core_map_record = 12127` appears in the Stage21 witness JSON;
  `audit_c1.md` says "+16 over Map 12,127"; `THEORY_LEDGER.md` line 20 lists
  `d=8 >= 12127`; `wave2/.../report.md` has tables for `core_d8_12127` and
  `esc_d8_12127`; `wave2/referee/wave2_verdict.json` has scalar stats
  (`n_words=12127`, `rate=3.239434`, `valid=true`) for
  `esc_d8_spinor_odd_z14_12127`. None of these is a point list.
- The only coordinate source referenced by repo code is external:
  `p4_phaseA_fano_cd8_and_unjam.py` sets
  `CORE_DIR = /mnt/nvme2tb/shannon_exact_attack/sprint4_goal_campaign/crack3_asym_quotients`
  and loads `core_d8_12127.txt`. **`/mnt/nvme2tb` is not present on this
  machine**, so the file is unavailable for inspection/verification.
- Scanned 2,116 files in the relevant repo trees: no file has `12127` in its
  name; no text/JSON file is a 12127-row coordinate dump (the only ~12127-line
  files are the known 12143/12119/12111 witnesses); the plane4 handoff JSONs
  embed no numeric list larger than 120 elements.
- None of the three `CORE_THEORY_MAP.md` files literally contains "12127":
  the c7_frontier_v2 map currently lists 12143, the stage25 map lists 12119,
  and the stage26 map lists neither.

Thus 12127 is recorded as *claimed / prose-only, not independently verified in
this checkout*. It is in any case superseded by the verified 12143 record.

## 7. d=8 record provenance ladder (exact evidence)

| M | rate = M^(1/8) | Provenance | Independent exact status here |
|---|---|---|---|
| **12143** | 3.2399682127669966 | Stage21 cycle1 C1; `ShannonC7/Stage21Records.lean` theorem `alpha_c7_pow8_ge_12143` (line 2537) via `c5_baseR5_het_lift` (line 2295) + witness JSON; staged `data/d8_stage21_12143.txt` (sha `79e5decb…`) | **Verified**: reconstructed from parsed tries/Lists, row-for-row equals staged, 0 conflicts / 73,720,153 pairs |
| **12127** | 3.2394342693466327 | Claimed prior `CORE_THEORY_MAP` / `core_d8_12127` record; external `CORE_DIR/core_d8_12127.txt`; prose/metadata in `THEORY_LEDGER.md`, wave reports | **Unverified here**: no explicit coordinates in repo; external path absent |
| **12119** | 3.2391670664444128 | `ShannonC7/Pow8Lower.lean` theorem `alpha_c7_pow8_ge_12119` (line 459) by `chosenBlocks8` block union; plus Stage25 `d8_venn_v2x4_12119.json` / staged `data/d8_venn_12119.txt` (sha `309ed5c7…`) | **Verified**: arithmetic sum 12119; regenerated block union 0 conflicts (73,429,021 pairs); separate venn witness also 0 conflicts |
| **12111** | 3.2388997091597522 | Stage5 Track1D GPU `WIT_STRIKE3_D8_FINAL_d8_sz12111.txt` (sha `eeda6768…`) decoded big-endian base-7; Stage23 cycle2 `wb_s23c2_wave1a_d8_W66666_12111.json` seeded 33×367 d=8 feeds | **Verified**: decoded coords equal staged `data/d8_WIT_STRIKE3_12111_coords.txt` (sha `48285d23…`); 0 conflicts / 73,332,105 pairs |
| **10633** | 3.1866324677384887 | `research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/d8_M10633.txt` (sha `8b7e0a13…`), d=8 `|H|=49` linear quotient, 217 cosets | **Verified**: staged copy byte-identical; 0 conflicts / 56,525,028 pairs |

The ladder is ordered by size; 12143 is the current verified d=8 record. None of
these finite lower records alone implies anything about any asymptotic
upper bound, and none is presented as a candidate here.

## Discrepancies / notes

1. `ShannonC7/Stage21C1.lean` does **not** exist in this checkout. The 12143
   theorem is `ShannonC7.Stage21Records.alpha_c7_pow8_ge_12143` in
   `ShannonC7/Stage21Records.lean` (line 2537); `Stage21C1` is only a label
   in some audit prose.
2. The two listings in the witness metadata (`baseR5_lift_formula`) refer to
   the same coefficients in different orders (see §4).
3. The baseR5 fiber coordinate projection overlaps F0∩F2 = 32 elements; this
   is legal because fibers 0 and 2 are non-adjacent in C5. All actual
   embedding conflicts are 0.
4. No falsified claim was found; the only negative finding is the absence of
   explicit 12127 coordinate data in this checkout.
