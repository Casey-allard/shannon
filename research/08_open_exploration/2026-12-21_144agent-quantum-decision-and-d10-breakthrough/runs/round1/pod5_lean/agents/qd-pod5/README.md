# qd-pod5 — Lead master module: O(M)/structural kernel certificate for d=10 M=134705 (and d=5 M=367)

## Result
`Pod5LeadMaster.lean` is a standalone Lean 4.32.2 (`import Init`, `import Init.Omega`) module that
kernel-proves the full 134705-point d=10 seed packing:

```lean
theorem QdLead.d10_M134705_exists :
    ∃ S : List (QdLead.Z7Point 10), QdLead.p5Z7Packing 10 S ∧ S.length = 134705
```

The witness `QdLead.d10List` is the disjoint union of five Cartesian rectangles in Z7^5 x Z7^5:

`S = (H x H) ∪ (E x C1) ∪ (B0 x E) ∪ (F x G) ∪ (Gp x F)`

with sizes H=363, E=4, C1=358, B0=358, F=4, G=9, Gp=9 and
363*363 + 4*358 + 358*4 + 4*9 + 9*4 = 134705.
`tools/gen_d10_factors.py` + `tools/d10_factors.json` show this decomposition equals the raw
`seeds/d10_M134705.json` point set exactly (134705/134705 distinct points, seed sha256
c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b).

## Proof architecture
- The d5 M=367 bitset checker/proof from worker `qd-p5-w03` is included (with attribution) as the
  front section; its `QdP5W03.p5Seed367_check` and `QdP5W03.p5M367_packing` are kernel-checked
  (copied pure-Lean code, no import outside Init/Init.Omega).
- The 7 factor lists are explicit `Z7Point 5` lists in the master module (verified equal to the
  factor sets of `d10_factors.json` by generation).
- Each factor packing is checked by `p5FastCheck ... = true := by decide` (bitmask conflict-ball
  checker) and lifted by `p5FastCheck_sound`.
- Each of the 8 zero-conflict factor pairs is checked by `crossOK ... = true := by decide`
  (H-E 1452, H-F 1452, E-B0 1432, C1-G 3222, C1-F 1432, E-G 36, B0-Gp 3222, F-Gp 36 pair checks).
- Generic proved lemmas: `conflict_cat_iff` (conflict splits across halves),
  `rectPacking` (product of packings is packing), `rectCross` (one cross-free factor pair
  suffices for two rectangles), `unionPacking` (union of packings with cross nonconflict),
  `rectCross`/`unionPacking` assembled into `d10_packing`; `d10List_length` proves length 134705.

All exported declarations have `#print axioms` receipts in `compile.log` / `axioms.log`; axiom union
is `{propext, Classical.choice, Quot.sound}` (subset of allowed).

## Evidence
- Compile: `/opt/homebrew/bin/lean Pod5LeadMaster.lean` exit 0, real 16.37 s / user 23.42 s.
- 38 `#print axioms` declarations; no compile errors/warnings.
- Strict v1.1.0 verifier `--manifest lean_manifest.json --rerun-lean`: ok true, status verified,
  accepted_as_certificate 1, 0 failed checks (`verifier_result.json`, `verifier_stdout.txt`).
- Source sha256 `bae4b70833c11f112d6a7c54bbcdcbf59a533b6faefcdbcc415cf908c7ee91a7`.

## Honest scope
Kernel-certifies the existing finite d=10 seed M=134705 (and d=5 M=367 in the included front
section) as a cyclic-L∞ packing. M=134705 < 135093 (the d=10 threshold above the certified
3.2588407547461085 baseline), so this is certification/structure only and does not move the
certified corridor. No claim is made about alpha*(C7^2) or new records.
