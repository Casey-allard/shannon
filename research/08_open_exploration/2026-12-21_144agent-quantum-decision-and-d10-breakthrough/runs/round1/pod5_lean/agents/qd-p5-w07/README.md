# qd-p5-w07 — exact d10 M=134705 structural analysis + generic Lean rectangle-union packing theorem

**Pod:** Pod 5 (Lean 4.32.2 certification), Round 1
**Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
**Status:** complete; seed structure verified exactly in Python, generic Lean theorem compiled with `#print axioms` audit and accepted by the campaign verifier (`--rerun-lean`).

## 1. Result in one paragraph

The d=10 `M=134705` seed (`sha256 c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`) is **not** a Cartesian product in file order. Its 134705 points split exactly into **5 disjoint rectangles** in `Z7^5 × Z7^5` with factor sets `H (363), E (4), C1 (358), B0 (358), F (4), G (9), Gp (9)` (1105 factor points total):

```
S = (H×H)  ∪  (E×C1)  ∪  (B0×E)  ∪  (F×G)  ∪  (Gp×F)
    131769     1432        1432        36        36        = 134705
```

with zero overlap and exact equality to the seed point list. The 7 factor sets are themselves packings in `Z7^5`, and every pair of distinct rectangles is separated in one half by a cross-independent factor pair. Equivalently, the construction refines to **6 disjoint atom sets** (`B=H` 363, `R=E` 4, `Q=F` 4, `X0` 349, `XH=Gp` 9, `XV=G` 9; 738 distinct half-values, shared by both halves) and **7 product blocks**: `B×B, R×X0, R×XH, Q×XV, X0×R, XH×Q, XV×R` whose sizes sum to `131769 + 1396 + 36 + 36 + 1396 + 36 + 36 = 134705`.

The Lean deliverable is a fully proved generic theorem
`Pod5W07.rectangleUnion_packing` (alias of `Pod5W07.blocksPoints_packing`): any finite list of product rectangles in `Z7^(d1+d2)` whose factors are packings, whose rectangle pairs are separated by a cross-independent half, and whose rectangle pairs have a disjoint half, is a packing of size exactly `∑ |A_i|·|B_i|`. A follow-up (`w08/w09`) instantiates it with the 5-rectangle or 7-block data below; no `d=10` pairwise `decide` is required.

## 2. Files delivered

| File | sha256 | Purpose |
|---|---|---|
| `qd-p5-w07.lean` | `f3d60868332ae80573bb9b08c5248007164c7c2fe1d484076705ae03845b7d2d` | standalone Lean 4.32.2 (`import Init`) module, 24 exported theorems |
| `compile.log` | `7c05db7854adcbca5669e7d861f1d2e64794d24183e182b424131997c74daedd` | `lean qd-p5-w07.lean` stdout incl. all 24 `#print axioms` lines |
| `axioms.log` | `677d1be7eaf615013970d79218bfa89e18514482d23de00e7d0b8193beb1a910` | parsed axiom audit; union `{propext, Classical.choice, Quot.sound}` |
| `exit_code.txt` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` | `0` |
| `lean_manifest.json` | `179f60aa5b4708904d4eebf311047e7c946551973f1217347ec6e28afb013a6f` | strict v1.1.0 `lean_module` manifest mirroring prior agents' format |
| `analyze_d10_structure.py` | `ba009ef074f09ce416f895648c8a18171b0c4a72154abbdb4154058c3dc080f0` | exact structural analysis of the seed (no imports beyond stdlib) |
| `certificate_data.json` | `03068319ba258c61db6e35b573081b4dbc4448135b00d6d2a989ca90da066a35` | minimal factor sets, 5 rectangles, 7 atom blocks, separation tables, index maps |
| `structure_report.json` | `f20df863a5fc512e660781327845f20518bf20bc3481f6c8e2dd19534d266ddf` | fiber census, all counts, verification booleans, hashes |
| `analysis_output.txt` / `analyze_stdout.txt` | `0b9f3127df2545a001afc7a8aade408242bd60fdaaf1aeaa834ad171c8bb51eb` | captured analyzer stdout (stderr empty) |
| `verify_certificate_standalone.py` | `4c062b5a7c67b58d3fca28e54020ef007620afdb2b3e5abdcbee0aba6c4b1d61` | independent re-verifier (shares no code with analyzer) |
| `standalone_verification.json` / `.txt` | `cddc358f...` / `1ddba032...` | 204 checks passed, `VERIFIED` |
| `shared_verifier_d10_seed.json` / `.log` | `541ce4aa...` | campaign `checks/verify_lower_and_quantum.py` v1.1.0 accepted the seed (`status: verified`) |
| `verifier_result.json` / `.log` | `224aa302...` | campaign verifier on `lean_manifest.json` with `--rerun-lean`: `verified`, 0 failed checks |
| `build_manifest.py` | `0489cdb3...` | deterministic regeneration of `axioms.log` + `lean_manifest.json` from `compile.log` |

## 3. Exact structural decomposition

### 3.1 Fiber census

- `d=10`, `M=134705`, all coordinates integers in `[0,6]`, all points distinct, seed is lexicographically sorted.
- Distinct first-half values: **738**; distinct second-half values: **738**; distinct full pairs: **134705**.
- Row (first-half) fiber-size histogram = `{363: 363, 358: 4, 9: 4, 4: 367}`; identical column histogram.
- File-order run lengths of equal first-half values have the same histogram `{363: 363, 358: 4, 9: 4, 4: 367}` with **738** runs.
- The two 4-row fibers: `E` (rows of size 358) and `F` (rows of size 9); the 367 rows of size 4 split into 358 rows with common fiber `E` and 9 rows with common fiber `F`.

### 3.2 Six atoms (recovered from row fibers only; also partition column halves)

| atom | size | role |
|---|---:|---|
| `B` | 363 | rows of size 363 (also their common column set); `H = B` |
| `R` | 4 | rows of size 358; `E = R`; lead's 4 explicit points match exactly |
| `Q` | 4 | rows of size 9; `F = Q`; lead's 4 explicit points match exactly |
| `X0` | 349 | rows of size 4 with fiber `R`, minus `XV`; `C1 = X0∪XH`, `B0 = X0∪XV` |
| `XH` | 9 | rows of size 4 whose fiber is `Q`; `Gp = XH`; lead's 9 explicit points match exactly |
| `XV` | 9 | columns/rows `rows[Q]`; `G = XV`; lead's 9 explicit points match exactly |

The six atoms are pairwise disjoint, total `363+4+4+349+9+9 = 738`, and their union is exactly the set of distinct first-half values and also the set of distinct second-half values. Column-side groups verify the same partition: `B→B`, `X0∪XH→R`, `R→X0∪XV`, `Q→XH`, `XV→Q`.

Provenance against `seeds/d5_M367.txt` (`I5`, `|I5|=367`, sha256 `d10f43a2...`): `H ∪ E = I5`, `E ⊂ I5`, `H = I5 \ E`, and `X0 ∪ XH ∪ XV = I5 + (0,0,0,6,0)`; the Gao gadget profile `(a,t,s,o,h,v) = (367,4,367,349,9,9)` is recovered exactly. Explicit lead point lists for `E, F, G, Gp` all match.

### 3.3 Lead's 5-rectangle form (primary certificate)

Factor sets (sorted lists in `certificate_data.json["lead_factor_sets"]`): `H=B, E=R, C1=X0∪XH, B0=X0∪XV, F=Q, G=XV, Gp=XH`; sizes `363, 4, 358, 358, 4, 9, 9`; total **1105** points.

| id | rectangle | factors | size |
|---:|---|---|---:|
| 0 | `H×H` | `H(363) × H(363)` | 131769 |
| 1 | `E×C1` | `E(4) × C1(358)` | 1432 |
| 2 | `B0×E` | `B0(358) × E(4)` | 1432 |
| 3 | `F×G` | `F(4) × G(9)` | 36 |
| 4 | `Gp×F` | `Gp(9) × F(4)` | 36 |
| | **total** | | **134705** |

- All 7 factor sets are packings in `Z7^5` (exact brute-force cyclic-Chebyshev pair checks: `H` 65703 pairs, `E` 6, `C1` 63903, `B0` 63903, `F` 6, `G` 36, `Gp` 36; total **193593** pairs, 0 conflicts).
- The 8 stated zero-conflict factor pairs all verified: `H|E` (1452 pairs), `H|F` (1452), `E|B0` (1432), `C1|G` (3222), `C1|F` (1432), `E|G` (36), `B0|Gp` (3222), `F|Gp` (36); total **12284** pair checks, 0 conflicts. They separate all 10 unordered rectangle pairs (the chosen minimal assignment uses exactly these 8 facts).
- Note: `C1` and `B0` each contain `X0`; proving `C1`/`B0` independent from atoms also uses `X0|XH` and `X0|XV` (both cross-independent, 3141 pairs each); all 21 factor cross counts are in `certificate_data.json["lead_cross_independence_table"]`. Some other factor pairs are *not* cross-independent (e.g. `H|C1` has 1300 conflicts, `E|F` 4) — those are never used as separating sides.
- All 10 rectangle pairs have a disjoint factor (all factors are unions of pairwise-disjoint atoms), so the rectangles are pairwise disjoint; union = exact seed set (`sorted(expanded) == pts`).
- Total cached side-condition pair checks for the 5-rectangle instantiation: `193593 + 12284 = 205877`.

### 3.4 Six-atom / 7-block refinement (smallest data: 738 factor points)

`blocks = [(B,B), (R,X0), (R,XH), (Q,XV), (X0,R), (XH,Q), (XV,R)]`, sizes `131769, 1396, 36, 36, 1396, 36, 36`; sum **134705**; exact union equal to seed. In lead naming: `H×H`; `E×X0` and `E×Gp` (refining `E×C1`); `F×G`; `X0×E` and `G×E` (refining `B0×E`); `Gp×F`.

- 6 atom independence checks: **126513** unordered pairs (`B` 65703, `R` 6, `Q` 6, `X0` 60726, `XH` 36, `XV` 36), 0 conflicts.
- All 21 unordered atom-block pairs are separated by a cross-independent atom pair; the chosen rule uses **9 distinct atom cross facts** `{B|Q, B|R, Q|X0, Q|XH, R|X0, R|XV, X0|XH, X0|XV, XH|XV}` with **12131** unique pair checks (sum `25842` if checked per block pair).
- Total cached side-condition pair checks for the 7-block instantiation: `126513 + 12131 = 138644` (smaller than the 5-rectangle form), at the cost of 7 blocks and two same-length-pair blocks `(R,XH)` vs `(Q,XV)` and `(XH,Q)` vs `(XV,R)` that need a non-length argument for `Nodup`.

## 4. Exact verification trail (all exact integer arithmetic, no floats)

1. `analyze_d10_structure.py` (exit 0, empty stderr; stdout = `analysis_output.txt`): recovers atoms from fibers, checks partitions, builds both decompositions, brute-force checks all factor independences/cross-conflicts, materializes both unions, checks exact equality with the 134705-point seed, and cross-checks the d5 seed provenance. Outputs `certificate_data.json` (`sha256 03068319...`, 1,569,879 bytes) and `structure_report.json`.
2. `verify_certificate_standalone.py` (exit 0, empty stderr; **204/204 checks**, `RESULT: VERIFIED`): independently re-checks the seed schema, atoms, lead factors, all independence and cross tables, the 10 rectangle separations/disjointness, both union reconstructions, and both index maps (`point_to_rectangle`/`rectangle_left_index`/`rectangle_right_index` and `point_to_atom_block`).
3. Campaign shared verifier `checks/verify_lower_and_quantum.py` v1.1.0 on the seed: `status: verified`, `accepted: true` (bigint-grid + direct-bucketed methods agree; `M=134705` does **not** beat the certified baseline: root `3.2579046656`, threshold d10 `135093`). Saved as `shared_verifier_d10_seed.json/.log`.
4. Because within-rectangle factor independence and between-rectangle chosen-factor cross-independence are both brute-force exact, and rectangles are disjoint, the 134705-point d=10 set is an exact packing by the rectangle lemma; no O(M²) d=10 enumeration is needed (and the shared verifier's two independent d=10 algorithms also agree on 0 conflicts).

## 5. Lean 4.32.2 deliverable

`qd-p5-w07.lean`, standalone `import Init` (no Mathlib/Std), namespace `Pod5W07`. No `#eval`, no `native_decide`, no `sorry`/`admit`, no custom axioms; the campaign verifier's static scan is clean.

Key declarations (24 exported theorems, all audited):

- `Pod5W07.Z7Point`, `Conflict`, `Packing`, `CrossIndep` (cyclic Chebyshev conflict in `Z7^d`; `CrossIndep d A B := ∀ a∈A, ∀ b∈B, ¬ Conflict d a b`).
- `cat`, `cat_left`, `cat_right`, `cat_inj`, `conflict_cat_iff`: concatenation of half-points in `Z7^(d1+d2)` and the product conflict equivalence.
- `prodZ7`, `prodZ7_mem_iff`, `prodZ7_length`, `prodZ7_nodup`, `prodZ7_packing`, `prodZ7_cross`, `prodZ7_disjoint`: one Cartesian-product rectangle is a packing of size `|A|·|B|`, cross-independent factor pairs give cross-non-conflict, disjoint factor pairs give disjoint products.
- `blocksPoints`, `blocksWeight`, `blocksPoints_mem_iff`, `blocksPoints_length`.
- **`blocksPoints_packing`** and alias **`rectangleUnion_packing`**: the generic rectangle-union packing criterion, with the exact hypotheses `bs.Nodup`, each factor a `Packing`, pairwise `CrossIndep` on one side, pairwise factor disjointness on one side; conclusion `Packing (d1+d2) (blocksPoints bs) ∧ (blocksPoints bs).length = blocksWeight bs`.

Axiom audit: union over all 24 declarations is exactly `{propext, Classical.choice, Quot.sound}` (individual lines in `axioms.log`; `blocksPoints_packing`/`rectangleUnion_packing`/`prodZ7_packing` use `Classical.choice, Quot.sound, propext`; the rest use subsets). `lean qd-p5-w07.lean` exit code **0** (no stdout warnings/errors; `compile.log` holds the 24 `#print axioms` lines). Campaign verifier `--manifest lean_manifest.json --rerun-lean` → `lean_module verified`, 0 failed checks, deterministic replay (`verifier_result_rerun.json`).

## 6. Recommendation for w08/w09 (instantiation and final d10 Lean certificate)

1. **Use `Pod5W07.rectangleUnion_packing` with the 5 rectangles** `[(H,H),(E,C1),(B0,E),(F,G),(Gp,F)]`, `d1=d2=5`, factor lists from `certificate_data.json["lead_factor_sets"]` (sorted 5-tuples, 1105 points). This needs 10 pair obligations and the 8 cross facts above (`H|E, H|F, E|B0, C1|G, C1|F, E|G, B0|Gp, F|Gp`); each factor is a packing. `Nodup` of the 5-block list is immediate from the distinct ordered length pairs `(363,363),(4,358),(358,4),(4,9),(9,4)` without comparing point values.
2. **Or use the 7-block atom refinement** with `[(B,B),(R,X0),(R,XH),(Q,XV),(X0,R),(XH,Q),(XV,R)]` if minimizing kernel pair checks matters: 738 points, 138644 cached side-condition pair checks vs 205877; but it has 21 block-pair obligations and two same-length pairs needing a small argument for `Nodup` (`R ≠ Q` or `XH ≠ XV`).
3. **Factor-checking in Lean:** encode each factor set as a `List (Z7Point 5)` (or `List Nat` rows converted with a prior `p5RowToPoint`-style helper) and discharge `Packing`/`CrossIndep` with a verified Bool checker (`decide` on a bucket/prefix-filtered checker is recommended; naive `decide` over all `193593+` pairs is slow but bounded at ~1.5–2×10^5 small pair comparisons, not O(M²)). Avoid any `native_decide` and keep the module `Init`-only.
4. **Final statement:** after instantiation, pair `(rectangleUnion_packing ...).1` and `.2` with the prior Master's `p5ThetaGe_of_z7Packing` (or a re-proved `Packing -> ThetaGe`) to state a kernel-certified `M=134705` packing in `Z7^10`. This is a structural/certification result only: `134705 < 135093`, so it does **not** beat the certified baseline `3.2588407547461085`; the threshold-beating target remains a Pod-3 construction (M≥135093 in d=10).
5. **Manifest hygiene:** mirror `lean_manifest.json` fields (`manifest_kind: lean_module`, `claim_id`, `files[0]` path/sha256/declarations, `lean.version/exit_code/log_path/command`, `axioms` exact sorted lists). Ensure every `#print axioms` line is in `compile.log` and that manifest `axioms` keys cover all listed declarations; run `checks/verify_lower_and_quantum.py --manifest ... --rerun-lean`.

## 7. Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod5_lean/agents/qd-p5-w07
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_d10_structure.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_certificate_standalone.py
/opt/homebrew/bin/lean qd-p5-w07.lean > compile.log 2> compile.stderr ; echo $? > exit_code.txt
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_manifest.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ../../../../../checks/verify_lower_and_quantum.py --manifest "$PWD/lean_manifest.json" --rerun-lean
```

No git commands, no installs, no `__pycache__`/`.pyc`, no compiled binaries; all writes stay in this directory.
