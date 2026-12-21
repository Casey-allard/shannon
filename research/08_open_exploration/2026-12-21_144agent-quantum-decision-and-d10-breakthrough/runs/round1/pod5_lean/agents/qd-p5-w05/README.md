# qd-p5-w05 — independent kernel certificate for d=6, M=1120 packing

**Status: PROVED (Lean 4.32.2 kernel), full witness.** Standalone module
`qd-p5-w05.lean`, `import Init` + `import Init.Omega`, exit 0, no `#eval`,
no `native_decide`, no `sorry`/`admit`, axioms subset
`{propext, Classical.choice, Quot.sound}`.

Claim scope: the certified d=6 integer packing number satisfies `M >= 1120`
for the seed witness `seeds/d6_M1120.json` (sha256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`). This is
an **intermediate record below the certified baseline** (d6 threshold is
`M >= 1198`); no corridor move or new world record is claimed.

## Main theorem

```lean
theorem Pod5.qdP5W05_d6_M1120_packing :
    p5Z7Packing 6 ((ann0 trie).map annPoint) ∧ ((ann0 trie).map annPoint).length = 1120

theorem Pod5.qdP5W05_d6_M1120_exists :
    ∃ S : List (Z7Point 6), p5Z7Packing 6 S ∧ S.length = 1120
```

Here `p5Z7Packing 6 S` is the canonical `Nodup ∧ pairwise nonconflict`
predicate from the Pod-5 brief (`p5Cyc`, `Z7Point`, `p5Z7Conflict` are copied
verbatim from the prior Pod-5 modules). The witness list is the 1120 seed
rows re-partitioned into first-three-coordinate prefix buckets (a permutation
of the seed rows; `scripts/gen_final.py` independently re-checks all
`1120*1119/2 = 626,640` pairs and 0 conflicts, 0 duplicates in Python).

## Independent acceleration (distinct from a plain prefix-bucket checker)

1. **Nibble code representation.** A `Z7^3` triple `(a,b,c)` is encoded as the
   12-bit nibble code `a + 16*b + 256*c`. A point is represented by its
   3-coordinate prefix (the trie path) plus a 12-bit suffix code.
2. **Depth-3 prefix trie with structural neighbor enumeration.**
   `trie : Fin 7 → Fin 7 → Fin 7 → List Nat` maps the first three coordinates
   to the list of suffix codes in that bucket (generated literally from the
   seed; 334 nonempty leaves, max leaf size 8). `checkTrie` walks the trie and
   at every level only recurses into child pairs whose coordinate values are
   cyclically close (`=`, `+1`, `-1 mod 7`); `checkCross` considers the three
   neighbours, `checkSame` the diagonal plus the seven adjacent unordered
   pairs. No prefix-closeness test is ever performed at run time: the trie
   structure itself supplies candidate pairs. No plain `O(buckets^2)` scan.
3. **Table-free nibble conflict test.** For 12-bit codes `x,y`, set
   `z := x + (0x777 - y)`; because nibbles are `<= 6`, no borrow/carry across
   nibbles occurs and nibble `j` of `z` is `a_j + 7 - b_j ∈ [1,13]`.
   Cyclic closeness (`< 2`) is equivalent to that nibble being in
   `{1,6,7,8,13}`, tested by a 16-bit mask shift `((0x21C2 >>> v) &&& 1) == 1`.
   `close3` therefore checks only the three suffix coordinates (the prefix
   coordinates have already been validated by the trie path).
4. **Generic soundness chain (no per-instance trust).**
   - `close3_enc3`: `close3 (enc3 a b c) (enc3 d e f) = true ↔` the three
     cyclic distances are `< 2` (proved with `omega` over nibble arithmetic).
   - `close3_iff_valid`: the same statement for arbitrary `Valid3` codes.
   - `sameLeaf_sound`, `crossLeaf_sound`.
   - `checkSame2_sound`, `checkCross2_sound`, `checkSame1_sound`,
     `checkCross1_sound`, `checkTrie_sound`: induction through the trie
     recursion, yielding `(ann0 trie).Pairwise rel0`.
   - `rel0_noConflict` + `pairwise_map_of_forall_mem` +
     `pairwise_to_packing`: turns `rel0` on valid annotated entries into the
     canonical `p5Z7Packing 6` predicate on `(ann0 trie).map annPoint`.
   - `flat0_valid` (decide over 1120 codes) + `trie_valid` give validity of
     every leaf code; `ann0_length` (decide) gives length 1120.

## Kernel candidate ledger (`outputs/candidate_counts.json`)

Naive unordered pairs: **626,640**. Prefix-k candidate counts (natural coordinate order):

| prefix k | nonempty buckets | max bucket | same-bucket pairs | close cross-bucket pairs | candidate pairs |
|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 213 | 96,044 | 168,244 | 264,288 |
| 2 | 49 | 39 | 13,570 | 99,016 | 112,586 |
| 3 | **334** | **8** | **1,676** | **45,996** | **47,672** |
| 4 | 958 | 2 | 162 | 19,214 | 19,376 |
| 5 | 1,116 | 2 | 4 | 6,165 | 6,169 |

The implemented depth-3 trie performs exactly **47,672 leaf pair checks**
(1,676 within-leaf + 45,996 cross-leaf; a **13.145x** reduction versus naive)
and **5,062 internal recursion calls** (400 `same`, 4,662 `cross`); each leaf
pair is a 3-nibble `close3` test that short-circuits on the first
non-conflicting coordinate. The previous naive kernel estimate was
~1.75 ms/pair (~18 min for 626,640 pairs); the delivered module kernel-compiles
in **real 52.30 s, user 32.94 s, sys 1.89 s** on the shared host
(Lean 4.32.2, `/opt/homebrew/bin/lean qd-p5-w05.lean`; see `compile.time`).
The prototype depth-3 checker with the same recursion and candidate count
compiled in 37.3 s real when measured earlier on the same host.

## Verification receipts

- `qd-p5-w05.lean` sha256 `78e54b83e2394a06d52c3bd08f751e223418ee42e117daee0ec9a56b64243b00`
- `compile.log` (= 17 `#print axioms` lines, identical to `axioms.log`),
  `exit_code.txt` = `0`, `compile.time`: real 52.30 / user 32.94 / sys 1.89.
- Axiom union over the 17 exported declarations: `{Classical.choice, Quot.sound,
  propext}` (per-declaration map in `lean_manifest.json`).
- Strict v1.1.0 verifier with fresh Lean replay (`--rerun-lean`):
  `checks/verify_lower_and_quantum.py --manifest
  runs/round1/pod5_lean/agents/qd-p5-w05/lean_manifest.json --rerun-lean
  --json-out .../verifier_result.json`
  → `ok: true`, `status: "verified"`,
  summary `{checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1}`
  (`verifier_result.json`, `verifier_stdout.txt`).
- Static scan: 0 forbidden tokens outside comments, `Init` only imports.
  No `#eval`, no `native_decide`, no `sorry`/`admit`, no custom axioms.

## Files

- `qd-p5-w05.lean` — standalone Lean certificate (proof body + literal trie +
  main theorems + `#print axioms`).
- `compile.log`, `axioms.log`, `exit_code.txt`, `compile.time`.
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest.
- `verifier_result.json`, `verifier_stdout.txt` — strict verifier output.
- `outputs/candidate_counts.json` — candidate ledger.
- `scripts/gen_final.py` — seed verification + trie/data generation + assembly.
- `scripts/proof_body.lean`, `scripts/ending.lean` — proof template parts.
- `scripts/make_manifest.py` — manifest builder from `axioms.log`.
- `scripts/gen_proto.py` — timing prototype generator (development only).
- `README.md`, `submission.json`.

## Reproduce

From the campaign root:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod5_lean/agents/qd-p5-w05/scripts/gen_final.py
cd runs/round1/pod5_lean/agents/qd-p5-w05
/usr/bin/time -p /opt/homebrew/bin/lean qd-p5-w05.lean > compile.log 2> compile.time
echo $? > exit_code.txt
grep "depends on axioms\|does not depend" compile.log > axioms.log
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_manifest.py
```

## Honest blockers / limitations

- None for the stated d6 M=1120 packing claim; it is fully kernel-proved.
- The d6 M=1120 value is an intermediate record **below** the certified
  baseline (threshold `M >= 1198`); this certificate does **not** improve the
  certified lower bound for `Theta(C7)`.
- Only the d6 M=1120 target was assigned to this seat; no d5/d10 or new Pod-3
  record certificate is included here.
