# qd-p5-w05 — Round 2: generic d10 cross-trie / factor extension + d10 M=134753 candidate statistics

**Status: COMPILED Lean 4.32.2 generic extension (Round-1 trie machinery reused and extended); full d10 data-instantiated kernel theorem NOT completed before the Round-2 wrap-up order. Honest scope: scoped/generic result + exact Python-verified d10 decomposition/candidate statistics only.**

## What is proved in `qd-p5-w05.lean` (exit 0)

The primary module carries the generic kernel-checked machinery (no d10 literal data instantiation):

- All Round-1 generic depth-3 nibble-code trie soundness lemmas (`close3_enc3`, `close3_iff_valid`, `close3_comm_valid`, `checkSame2/1/0_sound`, `checkCross2/1_sound`, `checkTrie_sound`, `rel0_noConflict`, `valid3B_iff`).
- **New `checkCross0` + `checkCross0_sound`**: soundness of the cross-trie checker between two arbitrary trie nodes; yields `rel0 p q` for all `p ∈ ann0 t1`, `q ∈ ann0 t2`.
- **New d5 factor bridge**: `to5`, `annPoint_last_zero`, `p5Z7Conflict_iff_coords5`, `conflict6_iff_conflict5_to5`, `rel0_noConflict5`, `validSB`, `validSB_iff`, `trie_suffix_valid`, `ann0_suffix_props`, `factorList`.
- **New generic factor theorems**: `trie_pack5` (if `checkTrie t = true` and `(flat0 t).all validSB = true`, then `p5Z7Packing 5 (factorList t)`) and `trie_sep5` (if `checkCross0 t1 t2 = true` and both validity checks hold, then `Sep 5 (factorList t1) (factorList t2)`).
- Generic `p5Z7Conflict_symm_d`, `p5Z7Conflict_self_d`, `pairwise_to_packing_d`.

Axiom union over 17 exported declarations: `{Classical.choice, Quot.sound, propext}`. Static scan clean; `Init`/`Init.Omega` only; no `#eval`/`native_decide`/`sorry`/`admit`; compiled exit 0 in real 4.88 s (user 3.13 s, sys 0.37 s), `compile.log` = 17 `#print axioms` lines.

Strict v1.1.0 verifier with fresh Lean replay (`--rerun-lean`): `ok: true`, status `verified`, summary `{accepted_as_certificate: 1, checked: 1, failed: 0, passed: 1}` (`verifier_result.json`, `verifier_stdout.txt`).

## d10 M=134753 scoped statistics (Python-exact; `outputs/d10_candidate_stats.json`)

Witness: `runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`, sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94` (matches `661c3bf2...1e94`), d=10, M=134,753. Python exact checks: 134,753 unique points; reconstruction from the 9 rectangles equals the witness set; each of the 16 distinct factor sets is a d5 packing; all 36 rectangle pairs separated in the first or second half.

- 9 rectangles `R_i × F_i` (`R` classes of first-5-coordinate layers, `F` identical fibers):
  `(R_i size, F_i size)` = []
  sizes (R): [].
- Exact rectangles: (R,F) sizes: [{'F_size': 367, 'R_size': 32, 'i': 0, 'product': 11744}, {'F_size': 359, 'R_size': 327, 'i': 1, 'product': 117393}, {'F_size': 348, 'R_size': 3, 'i': 2, 'product': 1044}, {'F_size': 341, 'R_size': 5, 'i': 3, 'product': 1705}, {'F_size': 26, 'R_size': 5, 'i': 4, 'product': 130}, {'F_size': 19, 'R_size': 3, 'i': 5, 'product': 57}, {'F_size': 8, 'R_size': 19, 'i': 6, 'product': 152}, {'F_size': 8, 'R_size': 26, 'i': 7, 'product': 208}, {'F_size': 8, 'R_size': 290, 'i': 8, 'product': 2320}].
- 16 distinct factor sets (two cross-identifications: R6 = F5 of size 19, R7 = F4 of size 26).
- Depth-3 prefix-trie factor packing cost: total leaf pair checks **26069** across the 16 distinct factor tries (first-3-coordinate prefix, suffix nibble code; same depth-3 machinery as Round 1, 3-coordinate `close3`).
- 36 pair separations: 26 separated in first half, 10 in second half. Direct cross-pair checks would be **75977**; using the trie `checkCross0` recursion only **5487** leaf-level suffix checks survive, over 4477 close prefix-bucket pairs (≈ 13.8× reduction).
- Baseline: d10 threshold is M ≥ 135,093; M=134,753 is **340 short**; intermediate record only, no corridor move claimed.

## Honest limitations / blocker

- The Round-2 wrap-up order arrived before the d10 literal tries (16 factor tries + 36 cross check `by decide` proofs + product/Cartesian expansion theorem `expand_packing` and the final `p5Z7Packing 10 d10Witness`) could be generated, compiled and verified. **No full d10 kernel theorem is claimed in Round 2.**
- Delivered instead: the compiled generic cross-trie/factor extension (all soundness lemmas ready for the d10 instantiation), and exact Python-verified candidate statistics for the d10 M=134753 decomposition.

## Files

`qd-p5-w05.lean`, `compile.log`, `axioms.log`, `exit_code.txt`, `compile.time`, `lean_manifest.json`, `verifier_result.json`, `verifier_stdout.txt`, `outputs/d10_candidate_stats.json`, `scripts/analyze_d10.py`, `scripts/round1_base_proof_body.lean`, `README.md`, `submission.json`.

## Reproduce

From campaign root:
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error runs/round2/pod5_lean_round2/agents/qd-p5-w05/scripts/analyze_d10.py
cd runs/round2/pod5_lean_round2/agents/qd-p5-w05
/usr/bin/time -p /opt/homebrew/bin/lean qd-p5-w05.lean > compile.log 2> compile.time
```
