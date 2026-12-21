# qd-p5-w10 Round 2 — d10 M=134753 trie statistics, factor-block tooling, scoped kernel certificate

Work confined to `runs/round2/pod5_lean_round2/agents/qd-p5-w10/`. Input witness:
`runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`,
sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`
(byte-identical copy `witness_d10_M134753.json`), d=10, M=134753, 134753 unique points,
0 conflicts. **Honest scope: 134753 < 135093 baseline-beating threshold; no corridor move.**

## Delivered primary (fast, compiled, strict-verifier accepted)

`qd-p5-w10.lean` is the **scoped tree-checker certificate for the first 512 points**
of the d10 witness (`logs/witness_d10_sub512.json`), compiled exit 0 in 13 s:

```lean
theorem Pod5.d10Sub512_check : qdCheckTree 10 10 d10Sub512Root = true := by decide
theorem Pod5.d10Sub512_length : (qdLocalRows 10 d10Sub512Root).length = 512 := by decide
theorem Pod5.d10Sub512_packing :
    ∃ S : List (Z7Point 10), p5Z7Packing 10 S ∧ S.length = 512
```

- Lean 4.32.2, `import Init`, `import Init.Omega`; no `#eval`, `native_decide`,
  `sorry`/`admit`/`axiom`; compile.log = 27 `#print axioms` lines, zero errors/warnings.
- Axiom union over 27 declarations: `{propext, Classical.choice, Quot.sound}`;
  check/length depend on no axioms, packing on those three.
- Files: `compile.log`, `axioms.log`, `exit_code.txt` (`0`), `compile.time` (`real_seconds 13`),
  `lean_manifest.json` (strict v1.1.0, 27 declarations),
  `verifier_result.json` / `verifier_stdout.txt` (shared verifier v1.1.0: ok=true,
  accepted_as_certificate=1, 1/1 passed). Own verifier run without `--rerun-lean`.

## Priority B — d10 M=134753 prefix/trie measurements (complete exact)

`tools/trie_work_analysis.py` mirrors the full-depth recursive prefix-trie checker
incrementally (no 3^k explosion). Full output: `logs/d10_trie_work_full.json/.stdout`.

| depth t | nonempty prefix nodes | close distinct node pairs | digit comparisons at level t |
|---:|---:|---:|---:|
| 0 | 1 | 0 | 21 |
| 1 | 7 | 7 | 21 |
| 2 | 49 | 196 | 490 |
| 3 | 341 | 4,407 | 10,509 |
| 4 | 666 | 6,661 | 17,077 |
| 5 | 710 | 2,014 | 7,477 |
| 6 | 4,577 | 39,448 | 94,832 |
| 7 | 20,482 | 202,134 | 482,030 |
| 8 | 122,754 | 1,877,725 | 4,477,912 |
| 9 | 133,253 | 708,760 | 2,164,740 |
| 10 | 134,753 | 0 | 719,292 |

**Total 7,974,401 digit comparisons** (for comparison, Round-1 d8 M=12143 full trie
had 620,017 digit comparisons and compiled in 664.5 s wall under shared load).
The d10 full trie is therefore ~12.9x more kernel reduction than d8, plus a
~58 MB nested literal tree (~418k nodes). Not attempted as a full Lean run within
the Round-2 wrap-up window; no full-trie theorem is claimed. Prefix-node counts
1,7,49,341,666,710,4577,20482,122754,133253,134753 are exact.

## Factor decomposition tooling (ready for full certificate)

`tools/extract_d10_blocks.py` extracts and verifies exactly the 7 two-half
Cartesian rectangles (split Z7^5 x Z7^5) from the canonical gadget factor lists
(copied read-only input `inputs/input_w09_base_data.json`):

Blocks (first x second): `B x B` 359x359=128881; `R x X0` 8x322=2576;
`PH x XH` 8x26=208; `PV x XV` 8x19=152; `X0 x R` 322x8=2576;
`XH x PV` 26x8=208; `XV x PH` 19x8=152. Sum = **134753**.
Exact checks: every factor is independent in Z7^5; all 21 block pairs are
cross-independent in at least one half; sorted union equals the 134753 witness
points exactly. Output `blocks_d10_M134753.json`, log `logs/d10_blocks_extract.log`.

`tools/lean_cert_compiler.py` was extended with `--checker rect --blocks ...`
(generic `QdRect` factor-list soundness in `tools/lean_rect_prelude.lean`:
`Pod5.qdCheckRects_sound`). It emitted the full 134753-point rect module
`scratch/d10_full_rect_naive_checker.lean` (74 KB) and strict template
`logs/d10_rect_manifest_template.json` / stats `logs/d10_rect_emit_stats.json`.
A full naive `decide` compile was launched and stopped under the wrap-up order
at ~2:43 CPU / 8:43 wall without finishing (naive kernel work ~426k factor-pair
comparisons x 5 digits ~ 2.1M digit comparisons under shared load); **not claimed**.
The tooling and module are ready for a later full run or a trie-factor optimization
(measured trie-factor work: ~75k digit comparisons total).

## Round-1 compiler still valid and reusable

`tools/lean_cert_compiler.py` retains `bucket`, `tree` and new `rect` modes;
`tools/lean_prelude.lean`, `tools/lean_tree_prelude.lean`,
`tools/lean_rect_prelude.lean`; `tools/make_synthetic_witness.py`,
`tools/measure_prefix_buckets.py`. Round-1 synthetic validation artifacts remain at
`runs/round1/pod5_lean/agents/qd-p5-w10/synthetic*` (both checkers accepted by the
shared verifier).

## Blockers / status

- No full d10 M=134753 kernel theorem is claimed by this worker; primary is the
  compiled 512-point scoped subset. Lead's independent full certificate is separate.
- Naive full rect `decide` was too slow under shared load; trie-factor variant is
  measured (~75k digit comparisons) and ready as next step.
- All files under this agent directory; no protected paths touched.
