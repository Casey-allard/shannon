# qd-pod5 Round-2 lead master — FULL kernel certificate for d10 M=134753

## Result
`Pod5LeadR2Master.lean` (Lean 4.32.2, `import Init`, `import Init.Omega` only) kernel-proves the
full 134753-point d=10 witness (runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json,
sha256 661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94):

```lean
theorem QdLead.d10_M134753_exists :
    ∃ S : List (QdLead.Z7Point 10), QdLead.p5Z7Packing 10 S ∧ S.length = 134753
```

Witness `QdLead.d10List` is the disjoint union of 9 Cartesian rectangles `RC_i × F_i`
in Z7^5 × Z7^5 (exact equality to the verified seed; Python audit in `tools/certificate_data_M134753.json`):
row class sizes [32,327,3,5,5,3,290,26,19], fiber sizes [367,359,348,341,26,19,8,8,8];
32*367 + 327*359 + 3*348 + 5*341 + 5*26 + 3*19 + 290*8 + 26*8 + 19*8 = 134753.
Row classes equal column classes up to permutation [0,1,3,2,5,4,6,7,8]; all 18 factor sets are Z7^5
packings and all 36 rectangle pairs have a row-factor or fiber-factor zero-conflict separation.

## Proof architecture
- Front: worker qd-p5-w03's Round-1 bitset `p5FastCheck` checker soundness (included, pure Init).
- Generic composition (from Round-1 lead): `conflict_cat_iff`, `rectPacking`, `rectCross`,
  `unionPacking`, `crossFlip`, plus new bitset cross checker `p5CrossFast` with proved soundness
  (`p5CrossFast_sound`, `rectCrossFast`), built from `p5BallUnion_spec`, `p5Ball_testBit`, `p5Bits_spec`.
- Concrete: 9 class lists C0..C8 and 9 fiber lists F0..F8 explicit sorted Z7^5 lists; each packing by
  `p5FastCheck ... = true := by decide` (`C{i}_check`, `F{i}_check`); 36 selected cross-free pairs by
  `crossOK ... = true := by decide` (26 row, 10 col; 75,977 pair checks); `R{k}_pack`,
  `x_{i}_{j}`, `crossU_{j}_{k}`, prefix unions `U1..U9`, final `d10_packing`, `d10List_length`,
  `d10_M134753_exists`.

## Evidence
- `/opt/homebrew/bin/lean Pod5LeadR2Master.lean`: exit 0; successful compile real 201.47 s, user 104.79 s, sys 13.03 s
  (heavy shared-load wall; zero errors/warnings). 132 `#print axioms` declarations; union {propext, Classical.choice, Quot.sound}.
- Strict verifier v1.1.0 `--manifest lean_manifest.json`: ok true, status verified, accepted_as_certificate 1,
  0 failed (`verifier_result.json`, `verifier_stdout.txt`). Source sha256 a9ceac4d3ed58df3db8f33405b84eaf30a4195d83b7bf1ecca9f4d17037d29e3.
- Python analysis: tools/gen_lead_r2.py, tools/certificate_data_M134753.json (9x9 quotient, exact seed match, packings,
  cross-free matrices, 75,977 pair checks). Witness verified independently by shared verifier v1.1.0 (`tools/verify_M134753.json`).

## Honest scope
Certifies the verified finite d=10 M=134753 seed (equal prior BPZ recovery; 340 short of baseline-beating
threshold 135093). No new record, no certified-corridor move, no claim on alpha*(C7⊠2) or Theta(C7).
Any newer Pod-3 record requires a fresh instantiation; the generic bucket/cert compiler remains in Round 1.
