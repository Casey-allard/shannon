# qd-p5-w09 — independent full kernel certificate for the d=10 M=134705 packing

## Result

`qd-p5-w09.lean` (standalone Lean 4.32.2, `import Init`, `import Init.Omega`)
compiles cleanly (`exit_code.txt` = `EXIT=0`, zero errors; see `compile.log`,
`time.log`) and kernel-proves:

* `W09.w09_d10_packing : Packing 10 d10Points`
* `W09.w09_d10_length : d10Points.length = 134705`
* `W09.w09_d10_certificate : Packing 10 d10Points ∧ d10Points.length = 134705`
  (`Packing d S` = `S.Nodup ∧ ∀ x∈S, ∀ y∈S, x≠y → ¬ Conf d x y`, with
  `Conf d x y := ∀ i, cyc7 (x i).val (y i).val < 2`; `Z7Point d := Fin d → Fin 7`.)

Full axiom audit is in `compile.log` / `axioms.log` (214 `#print axioms`
lines): axiom union exactly `{propext, Classical.choice, Quot.sound}`; no
`sorryAx`, no `Lean.ofReduceBool`; 0 declared axioms; zero `sorry`/`admit`,
zero `native_decide`, zero `#eval`.

**Honest scope.** This certifies the existing seed witness `d10_M134705.json`
(sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`)
of size 134705. `134705^(1/10) = 3.25884031...` is just below the certified
baseline; the d=10 threshold to beat `3.2588407547461085` is 135093. No new
record or baseline beat is claimed; this is an independent redundancy
certificate for the full d10 M=134705 packing requested by the assignment.

## Method: base-13 bit-mask reflection + product-block decomposition

This is deliberately an alternative to plain bucket pair checks.

1. **Product-block decomposition (7 rectangles in Z7^5 × Z7^5).**
   From the read-only prior gadget (`lq-p3-w07/gadget.json`) let
   `I` (367), `R` (4), `Q` (4), `X = X0 ⊔ XH ⊔ XV` (349/9/9), `B = I \ R` (363).
   The seed point set is exactly the disjoint union of the seven Cartesian
   products
   `B×B, R×X0, R×XH, Q×XV, X0×R, XH×Q, XV×R`
   (sizes 131769, 1396, 36, 36, 1396, 36, 36; sum 134705). Python-side exact
   set equality with the seed is checked in `generate_lean.py` (no reliance on
   seed order). The six factor sets are all independent in Z7^5; all block
   pairs are either cross-independent in the first factor or in the second.

2. **Generic composition lemmas (proved in the file, pure `Init`).**
   `Conf_cat_iff` (conflict in a concatenated word splits per coordinate),
   `prodList_packing` (a product of two packings is a packing),
   `prodList_cross` (factor cross-independence separates two blocks),
   `prodList_disj` (factor disjointness separates two blocks),
   `packing_append` (disjoint, cross-independent packings concatenate),
   plus `crossNoConf_append_left`, `disj_append_left`, `nodup_of_sortedB`,
   `nodup_map_of_inj`, etc. The seven block packings and the 21 block-pair
   cross/disjoint facts are derived and concatenated into `d10Points`.
   The length is computed symbolically from `prodList_length` and reduces
   to `134705`.

3. **Reflected linear-time-algebra kernel checks.**
   Points of Z7^5 are encoded in **base 13**:
   `enc5 x = x0 + 13*(x1 + 13*(x2 + 13*(x3 + 13*x4)))` (`x_i ∈ 0..6`).
   Because digit differences lie in `[-6,6]`, base 13 separates all 5^5=3125
   signed difference vectors: two distinct words conflict iff their keys
   differ by a positive offset in `Dpos` (1562 values, defined compositionally
   as `DposEnum` from `{-6,-1,0,1,6}^5` and exported as a literal list `Dpos`).
   A set `A` of factor points is represented by the bit-mask
   `maskOf (A.map enc5) = OR_{x∈A} 1 <<< enc5 x`.
   `checkAux m Dpos` checks `(m &&& (m >>> d)) == 0` for every `d ∈ Dpos`.
   Soundness is proved generically (`testBit_maskOf`, `checkAux_no_pair`,
   `conf_key_offset`, `noConf_of_check`): if the check passes on a union list,
   no two distinct points of it conflict. `Disj` between factor lists is
   checked by mask-AND (`disj_of_mask_zero`), and sorted-key checks give
   `Nodup` (`sortedB` + base-13 injectivity `enc5_inj`).

4. **Only five concrete heavy kernel computations.**
   Five independent union sets (each verified by one `by decide` on
   `checkAux ... Dpos = true`, 1562 offsets of a ≤46 KB mask):
   * `U1 = F_B ++ F_R` (367)
   * `U2 = F_B ++ F_Q` (367)
   * `U3 = F_XH ++ F_XV` (18)
   * `U4 = (F_R ++ F_X0) ++ F_XV` (362)
   * `U5 = (F_Q ++ F_X0) ++ F_XH` (362)
   From these five `Packing 5` facts, all six factor packings and the nine
   needed factor cross-independence facts are extracted by the generic
   append-projection lemmas. Plus six `sortedB` checks and nine mask-AND
   disjointness checks (all cheap). Python independently verifies the same
   mask offsets with big integers (`python_verify.log`).

## Timing

Host was loaded (24-agent pod). `/usr/bin/time -p /opt/homebrew/bin/lean qd-p5-w09.lean`:
`real 368.45s`, `user 70.74s`, `sys 47.85s`, exit 0 (`time.log`).
The dominant cost is the five bit-mask `by decide` checks plus the
`Dpos = DposEnum` definitional equality (the latter alone measured
9.4s user in isolation). An early naive pair-loop `decide` over 67k pairs
did not finish in 10m42s wall, which motivated this GMP bit-mask method.

## Files / reproducibility

* `qd-p5-w09.lean` — final standalone certificate (sha256 in `lean_manifest.json`).
* `generate_lean.py` — reads read-only seeds/gadget, re-verifies the block
  cover, independence, cross/disjointness and mask checks in Python, and
  regenerates `qd-p5-w09.lean` byte-for-byte. Run with pinned Python:
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error generate_lean.py`.
* `python_verify.log` — Python-side verification output.
* `dev1.lean` — library-development copy (static library = first part of the
  generated file; not the deliverable).
* `compile.log` (= `axioms.log`) — raw Lean stdout with all `#print axioms`.
* `exit_code.txt`, `time.log`.
* `lean_manifest.json` — strict v1.1.0 `lean_module` manifest (214 declarations,
  per-declaration axiom sets).
* `verifier_result.json` / `verifier.log` / `verifier_stdout.txt` — pinned
  `checks/verify_lower_and_quantum.py --manifest lean_manifest.json` result:
  `ok: true`, `accepted: true`, 0 failed checks.
* `submission.json` — machine-readable summary.

## Cross-reference / relation to prior work

The generic torus→Theta blow-up theorem `Pod5.p5Master_torus_to_thetaGe` and
`Pod5.p5Master_z7_to_thetaGe` (prior campaign, read-only) take any discrete
`Z7^d` packing as a hypothesis; this file supplies an independent,
self-contained kernel proof of the d=10 M=134705 packing itself. The lead's
Round-1 master module independently certifies the same seed via a 5-rectangle
decomposition; this file is a second, structurally different certificate
(base-13 bit-mask reflection instead of per-pair/bucket checks).
