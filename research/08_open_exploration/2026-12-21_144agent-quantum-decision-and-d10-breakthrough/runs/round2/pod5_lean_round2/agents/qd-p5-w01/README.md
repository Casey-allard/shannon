# qd-p5-w01 — Round 2 (wrap-up delivery)

**Status:** Lean 4.32.2 module compiled exit 0; strict v1.1.0 verifier accepted 1/1 with `--rerun-lean`. **Honest scope: full d10 M=134753 kernel certificate NOT completed before the Round-2 wrap-up order.**

## What is kernel-proven here

`qd-p5-w01.lean` (sha256 `ae3053dadd65a1cc8585f6208c384463c07788ad62882b18a2c5639358ffe90e`) carries:

1. The complete Round-1 generic spatial-bucket checker, sound **and** complete:
   `QDP5.checker_sound`, `QDP5.checker_complete`, `QDP5.checker_iff_packing`, with
   `Point d := Fin d → Fin 7`, `Conflict`, `Packing`, `keyOf`, `keyNear`, `group`,
   `bucketsOK`, `checker`, and all 40 Round-1 declarations.
2. Closed **d=10 prefix-bucket instantiation corollaries** for arbitrary `k ≤ 10`:
   `QDP5.checker_sound_d10`, `checker_complete_d10`, `checker_iff_packing_d10`,
   `directChecker_sound_d10`.
3. A **kernel-certified scoped 9-point subset** of the d10 M=134753 witness
   (`runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`,
   sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`):
   `QDP5.witnessScoped : List (QDP5.Point 10)`, `witnessScoped_length : length = 9`,
   `witnessScoped_check : checker (by decide : 2 ≤ 10) witnessScoped = true`,
   `witnessScoped_packing : Packing 10 witnessScoped`, `witnessScoped_check_iff`.
   The 9 points are the first 9 points of the witness file in order.

## Audit statistics (Python, not Lean-kernel certified)

`audit_witness.py` (pinned Python, stdlib only) checks the witness sha256 and
size (134753 points, all distinct) and reports prefix-bucket candidate counts in
`audit_stats.json`: for k=1/2/3 nonempty buckets 7/49/341, unordered candidate
point pairs 3,891,399,599 / 1,667,371,215 / 710,688,313 versus 9,079,118,128
naive unordered pairs. It also rechecks the 9 selected points pairwise in Python.
These are Python audit numbers, **not** kernel-proved.

## Verification evidence

* Compile: `/opt/homebrew/bin/lean qd-p5-w01.lean`, exit 0, no warnings; time:
  `real	14.337 s
user	2.309 s
sys	0.357 s` (`time.log` = clean recompile; earlier ~14.3 s wall).
* `compile.log` / `axioms.log`: 48 `#print axioms` lines; axiom union
  `{propext, Classical.choice, Quot.sound}`.
* `verifier.log` / `verifier_result.json`: verifier v1.1.0, `ok:true`, `accepted:true`,
  `checked:1`, `passed:1`, `failed:0`, `accepted_as_certificate:1`; static scan clean,
  `--rerun-lean --trust=0` replay and axiom comparison pass.

## Blocker / remaining work

The full d10 M=134753 kernel certificate was **not** finished under the wrap-up
order. During Round 2 the 7-rectangle factor sets of the canonical PS gadget were
extracted and their hashes/structure identified (factors B=359, R=8, PH=8, PV=8,
X0=322, XH=26, XV=19; 7 product blocks; 11 unique zero-conflict factor pairs), but
only a generic-checker-backed scoped 9-point subset and Python stats are shipped.
No full 134753-point packing theorem, no factor-packing kernel proofs, and no
bitmask/rectangle certificate are claimed here. The generic `checker_sound_d10`
is ready for a complete witness module when more time is available.
