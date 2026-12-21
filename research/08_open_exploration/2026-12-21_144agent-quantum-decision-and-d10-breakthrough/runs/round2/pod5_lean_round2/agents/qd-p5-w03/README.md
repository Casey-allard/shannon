# qd-p5-w03 Round 2 — 18 d=5 factor-set packings + bitset cross-free criterion for the d=10 M=134753 9-rectangle witness

**Status: kernel-proved (Lean 4.32.2, exit 0; strict v1.1.0 verifier `verified`,
including `--rerun-lean`).**

## Deliverables in this module

Source: `qd-p5-w03.lean` (sha256 `3ca67c1f5565bd357c3895610986494298142760a75ab82ce511735e17397d2c`),
namespace `QdP5W03`.

1. **The 18 exact d=5 factor sets** of `runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`
   (sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`):
   - `p5R0..p5R8` — the 9 row classes `R_i` (first-coordinate values), sizes
     `[32, 327, 3, 5, 5, 3, 290, 26, 19]`;
   - `p5F0..p5F8` — the 9 row fibers `F_i` (second-coordinate values),
     sizes `[367, 359, 348, 341, 26, 19, 8, 8, 8]`.
   These are the exact 9 row classes / 9 fibers: the witness is the disjoint
   union `⊔_i R_i × F_i` with `Σ|R_i||F_i| = 134753` (reconstructed exactly in
   Python: `factor_claims_verified.json`).
2. **All 18 factor sets are `Z7^5` packings**, kernel-checked with the Round-1
   bitset checker `p5FastCheck` (`by decide`):
   - `QdP5W03.p5R<i>_check : p5FastCheck p5R<i> = true` and `_packing :
     p5Z7Packing 5 p5R<i>` for i=0..8 (and likewise `p5F<i>`),
   - lengths `p5R<i>_length`, `p5F<i>_length` by `rfl`.
3. **Generic bitset cross-free criterion**:
   - `p5BallUnion X = X.foldl (fun acc x => acc ||| p5Ball x) 0`,
   - `p5CrossFast X Y = ((p5BallUnion X &&& p5Bits Y) == 0)`,
   - `QdP5W03.p5CrossFast_sound : p5CrossFast X Y = true → ∀ x∈X, ∀ y∈Y, ¬ p5Z7Conflict 5 x y`
     (proved from `p5Ball_testBit`, `foldl_or_testBit`, `p5Bits_spec`),
   - `p5CrossFast_eq_true_iff` (completeness), `p5CrossFast_symm`,
     `p5CrossFast_swap_free`.
4. **All 36 pairwise rectangle separations** for the 9 rectangles:
   for every `i<j` exactly one coordinate is cross-free — 26 pairs are
   separated by `R_i`/`R_j` (first coordinate), 10 pairs by `F_i`/`F_j`
   (second coordinate).  Each pair has a kernel `by decide` bitset check
   (`p5CrossR<ab>_check` / `p5CrossF<ab>_check`) and a canonical-order theorem
   `p5CrossR<i><j>_free` / `p5CrossF<i><j>_free : ∀ x∈…, ∀ y∈…, ¬ p5Z7Conflict 5 x y`.
   The separator matrix is in `factor_stats.json` /
   `factor_claims_verified.json`.
   Each pair is separated by exactly one coordinate (never both, never neither).

Used for the 9-rectangle certificate: each `R_i × F_i` is a packing (factor
packings + product), and any two distinct rectangles are cross-free because
`R_i` vs `R_j` or `F_i` vs `F_j` is cross-free. This module certifies the
factor/separator ingredients; the final d10 assembly is lead-side.

## Axioms / compile / verifier

- `compile.log` = `axioms.log`: 99 `#print axioms` lines (all exported
  declarations), exit code **0**, Lean 4.32.2, `/opt/homebrew/bin/lean`.
- Exported 99 declarations: 9 generic criterion/bit lemmas + 18 factor lengths
  + 18 factor `_check` + 18 factor `_packing` + 36 canonical `_free`.
  (The source also contains the other kernel-checked helper/check declarations;
  the v1.1.0 baseline check stops after 100 unknown-identifier errors, so the
  manifest exports 99 declarations — all key exported theorems are included.)
- Axiom union = `{propext, Quot.sound}` (subset of allowed; `Classical.choice`
  unused): 18 declarations depend on no axioms (the `_length` theorems),
  18 on `[propext]` (the `_check` bitset decisions), 63 on
  `[propext, Quot.sound]` (54 packings/free/…: all generic + `_packing` +
  `_free`). Full mapping: `lean_manifest.json`.
- Compile: `/usr/bin/time -p /opt/homebrew/bin/lean qd-p5-w03.lean > compile.log
  2> compile.time`: `real 26.98`, `user 22.59`, `sys 1.45` s; exit 0.
- No `#eval`, no `native_decide`, no `sorry`/`admit`/custom axiom; imports
  only `Init`, `Init.Omega`.
- Strict v1.1.0 verifier:
  `checks/verify_lower_and_quantum.py --manifest .../lean_manifest.json --rerun-lean --json-out .../verifier_result.json`
  → exit 0, `ok: true`, `status: "verified"`, summary
  `{checked:1, passed:1, failed:0, accepted_as_certificate:1}`; static scan
  clean; replay pinned Lean matched all 99 captured axioms. Without
  `--rerun-lean` it is also `verified` (`verifier_result_norerun.json`).

## Independent Python checks (`factor_claims_verified.json`)

`scripts/extract_factors.py` recovers the 9 row classes / 9 fibers from the
witness exactly; `scripts/verify_factor_claims.py` independently checks all
18 factor sets are pairwise non-conflicting, all 36 separator pairs are
cross-free in exactly one coordinate, and the 9 rectangles reconstruct all
134753 witness points. All pass (`all_ok: true`).

## Files

`qd-p5-w03.lean`, `compile.log`, `axioms.log`, `exit_code.txt`, `compile.time`,
`lean_manifest.json` (`claim_id: pod5r2-qd-p5-w03`), `verifier_result.json`,
`verifier_stdout.txt`, `verifier_result_norerun.json`,
`verifier_stdout_norerun.txt`, `README.md`, `submission.json`,
`factor_sets.json`, `factor_stats.json`, `factor_claims_verified.json`,
`round2_meta.json`, `scripts/{extract_factors.py,gen_round2.py,make_manifest.py,verify_factor_claims.py}`.

## Honest scope

- Certifies the **18 d=5 factor sets** as `Z7^5` packings and the **generic
  cross-free criterion** plus all 36 factor-pair separations for the existing
  verified d=10 M=134753 witness. It does **not** itself prove the d=10
  M=134753 product packing or a new record; that is the lead's 9-rectangle
  assembly.
- The witness is the prior/recovered canonical BPZ-Gao M=134753
  (`367^2+8^2`), below the d=10 baseline-beating threshold 135093
  (`134753^(1/10) ≈ 3.2580207 < 3.2588407547`); no baseline-beat or new
  asymptotic claim is made.
- Blockers: none for the assigned Round-2 deliverable.
