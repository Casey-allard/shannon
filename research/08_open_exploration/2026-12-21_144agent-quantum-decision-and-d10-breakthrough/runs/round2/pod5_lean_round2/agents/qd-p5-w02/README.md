# qd-p5-w02 Round 2 — scoped Lean component for d10 M=134753

## Honest status: SCOPED COMPONENT, NOT A FULL d10 PACKING CERTIFICATE

Compiled and verifier-accepted Lean 4.32.2 module (`import Init`, `import Init.Omega`, no `#eval`,
no `native_decide`, no `sorry`/`admit`/custom axioms). It delivers:

1. The complete Round-1 generic 2-prefix spatial-bucket checker soundness chain, exported in this
   module: `bucketCheck_sound : bucketCheck bs = true -> RawPacking (bs.map Prod.snd).flatten`,
   `raw_to_packing : RawPacking S -> Packing (S.map ptToZ7)`, `rawConflict_iff_p5`,
   `bucketCheck_nodup`, `bucketCheck_noconflict`, etc.
2. **Kernel-certified packings in Z7^5 of five small canonical d5 gadget factors** occurring as
   exact row/fiber factors in the d10 M=134753 9-rectangle decomposition:
   - `gadget_R5` (8 points): `gadget_R5_packing : Packing gadget_R5_pts`
   - `gadget_PH5` (8 points): `gadget_PH5_packing : Packing gadget_PH5_pts`
   - `gadget_PV5` (8 points): `gadget_PV5_packing : Packing gadget_PV5_pts`
   - `gadget_XH5` (26 points): `gadget_XH5_packing : Packing gadget_XH5_pts`
   - `gadget_XV5` (19 points): `gadget_XV5_packing : Packing gadget_XV5_pts`
   Each is closed by kernel `decide` on `bucketCheck ..._buckets = true`, then transported by
   `raw_to_packing (bucketCheck_sound ...)`.
3. Exact rectangle-count arithmetic:
   `qd10_rect_count_arithmetic : 32*367 + 327*359 + 3*348 + 5*341 + 5*26 + 3*19 + 290*8 + 26*8 + 19*8 = 134753`.

**Not claimed / not proved here:** no d10 `Packing` theorem, no embedded 134,753-point list, no
certificate of the 367-point master factors `I` and `X`, no Lean proof of the 9-rectangle
composition/product/cross-separation lemmas, and no verification of the 36 pair separations. This
is a compiled scoped component only.

## d10 M=134753 witness and analysis (Python, exact)

Witness: `runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`
sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`, d=10, M=134753.
Its point set decomposes exactly into 9 disjoint rectangles `RC_i x F_i` with row class sizes
[32,327,3,5,5,3,290,26,19] and fiber sizes [367,359,348,341,26,19,8,8,8]; all products were
checked exact and total 134753. The 4 masters `I` (367), `X` (367), `PH` (8), `PV` (8) cover all 18
row/fiber factor sets by subset containment.

Exact k=2 2-prefix bucket candidate-pair counts computed for the planned full certificate:

| factor/master | size | k=2 candidate pairs | buckets | within | cross |
|---|---:|---:|---:|---:|---:|
| I (canonical_PS_I5) | 367 | 12,185 | 49 | 1,201 | 10,984 |
| X (X5) | 367 | 12,165 | 49 | 1,215 | 10,950 |
| X0 (X05) | 322 | 9,480 | 49 | 948 | 8,532 |
| B (B5) | 359 | 11,667 | 49 | 1,154 | 10,513 |

All 18 factor packings at k=2 sum to 63,065 candidate pairs; the 36 rectangle-pair cross
separations choose a valid row/fiber side per pair and total 13,474 k=2 candidate pairs (5,487 at
k=3). Of the four masters, `I` and `X` would need kernel certification (~24,350 pair checks); the
five small gadget factors proved in this module cover the small factors R5/PH/PV/XH/XV.

## Build and verification

Fresh compile from this directory:

```
/opt/homebrew/bin/lean qd-p5-w02.lean
```

Exit code **0**, Lean 4.32.2. Measured wall **4.47 s**, user **2.44 s**, sys (shared host load ~389
during Round-2 wrap-up; previous identical build: wall 3.23 s, user 2.39 s). `compile.log` contains
all 28 `#print axioms` lines, no errors/warnings. `axioms.log` is identical. Axiom union is exactly
`{propext, Quot.sound}` (allowed subset; no `Classical.choice`, no `sorryAx`); `gadget_*_length`
and `qd10_rect_count_arithmetic` are proved, and `qd10_rect_count_arithmetic` is axiom-free.

Strict verifier v1.1.0 with `--rerun-lean`:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error   <campaign_root>/checks/verify_lower_and_quantum.py   --manifest lean_manifest.json --rerun-lean --json-out verifier_result.json
```

Result: `ok: true`, `status: verified`, `summary: {"checked":1,"passed":1,"failed":0,
"accepted_as_certificate":1}` (including static forbidden-token scan, Init-only imports, manifest/
declaration consistency, and pinned Lean `--trust=0` replay). See `verifier.log` and
`verifier_result.json`.

## Files

`qd-p5-w02.lean`, `compile.log`, `axioms.log`, `time.log`, `exit_code.txt`, `lean_manifest.json`,
`README.md`, `submission.json`, `verifier.log`, `verifier_result.json`.
