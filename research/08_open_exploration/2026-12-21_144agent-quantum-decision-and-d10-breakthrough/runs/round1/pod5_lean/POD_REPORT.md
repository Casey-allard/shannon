# Pod 5 Round-1 report — Lean 4.32.2 O(M) bucket-checker certificates & exact rational Farkas verifier

Campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough` · tree `tree-a7e8c2de89848c9d` · shared task `task-39`

## Executive summary

- **Roster:** exactly 24 agents (lead `qd-pod5` + 23 direct workers `qd-p5-w01..w23`), no backups.
- **Artifacts:** 24/24 complete agent dirs, 24/24 strict v1.1.0 manifests verified (lead no-rerun pass), 1436 declarations with `#print axioms` (147 axiom-free), axiom union `{Classical.choice, Quot.sound, propext}`, 0 compile errors, 0 compile warnings.
- **d5 M=367:** FULL kernel certificate, two independent methods (w02 bucket partition; w03 bitmask conflict balls; also included in lead master).
- **d6 M=1120:** FULL kernel certificate (w04 trie; w05 independent alternative).
- **d10 M=134705:** FULL kernel certificate by exact 5-rectangle decomposition in lead `Pod5LeadMaster.lean`; independent attempts w08/w09 recorded honestly.
- **d8 M=12143 (bonus):** FULL kernel certificate via trie checker (w10), plus reusable certificate compiler.
- **Rational Farkas/PSD verifier:** exact rational LDL^T/Cholesky/Gram PSD theorems, executable exact rational checker soundness, Farkas/SDP infeasibility semantics, Schur complements, Q(zeta7) arithmetic, POVM Gram checker, end-to-end Fraction reference + fixtures + Pod-1 export guide. No concrete Pod-1 dual or Pod-2 POVM was available for instantiation in Round 1.
- **Honest scope:** all certified records are existing intermediate seeds below their baseline-beating thresholds; no certified-corridor move and no alpha*(C7⊠²) resolution is claimed.

## Milestones

### `d5_M367_full_kernel_certificate` — KERNEL-PROVEN

- Modules: `qd-p5-w02`, `qd-p5-w03`, `qd-pod5 (included p5Seed367_packing)`
- Methods: 2-prefix bucket partition, 12,172 candidate pairs (w02); base-7 conflict-ball bitmask, zero pair tests (w03); included in lead master (w03 code)
- Honest scope: Finite seed only; 367^(1/5)=3.257866 < certified baseline 3.2588407547; no corridor move.

### `d6_M1120_full_kernel_certificate` — KERNEL-PROVEN

- Modules: `qd-p5-w04`, `qd-p5-w05`
- Methods: depth-5 trie, 3,223 candidate pairs / 43,416 close evaluations (w04); independent alternative bundle (w05)
- Honest scope: Intermediate record below baseline-beating d6 threshold M>=1198; no corridor move.

### `d10_M134705_full_kernel_certificate` — KERNEL-PROVEN (lead master Pod5LeadMaster.lean; independent full certificate qd-p5-w09; qd-p5-w08 scoped conditional reduction, its full concrete attempt exit143 at 312s wall honestly not claimed)

- Modules: `qd-pod5 (Pod5LeadMaster.lean)`, `qd-p5-w09 (independent full 7-block bitmask certificate)`, `qd-p5-w08 (scoped conditional reduction)`, `qd-p5-w07 (structural analysis + generic rect-union)`
- Methods: exact 5-rectangle decomposition S=(HxH)∪(ExC1)∪(B0xE)∪(FxG)∪(GpxF); 7 factor packings via bitset decide; 8 crossOK factor-pair decides; generic rectPacking/rectCross/unionPacking lemmas
- Honest scope: M=134705 < d10 threshold 135093; certification/structure only, no baseline move.

### `d8_M12143_bonus_full_kernel_certificate` — KERNEL-PROVEN

- Modules: `qd-p5-w10`
- Methods: recursive prefix-trie checker; reusable Lean certificate compiler
- Honest scope: Intermediate seed below d8 threshold 12721; bonus, no corridor move.

### `oM_bucket_checker_generic_theory` — KERNEL-PROVEN

- Modules: `qd-p5-w01`, `qd-p5-w11`, `qd-p5-w12`, `qd-p5-w06`, `qd-p5-w07`
- Content: prefix-bucket checker soundness+completeness; explicit bucket certificate format with complexity accounting; cyclic wrap coverage and canonical unordered bucket pairs; product/rectangle/union composition and cross-free criteria

### `exact_rational_psd_cholesky_farkas_verifier` — KERNEL-PROVEN INTERFACE (no concrete Pod-1 dual or Pod-2 POVM supplied in Round 1)

- Modules: `qd-p5-w13`, `qd-p5-w14`, `qd-p5-w15`, `qd-p5-w16`, `qd-p5-w17`, `qd-p5-w18`, `qd-p5-w19`, `qd-p5-w20`, `qd-p5-w21`, `qd-p5-w22`, `qd-p5-w23`
- Content: rational matrix algebra core; LDL^T and Gram sum-of-squares PSD soundness; executable exact rational Cholesky and pivoting Schur checkers; Farkas infeasibility and SDP Farkas semantics; Schur complement block PSD library; Q(zeta7) exact arithmetic core; rational/complex POVM Gram checker; end-to-end Python Fraction reference + Lean fixtures + export tools
- Honest scope: Proves soundness of exact rational/cyclotomic certificate checkers and interface; does NOT certify any numerical Pod-1 m=11 dual or Pod-2 m=11 POVM (none available under Round-1 isolation).

## Open items / blockers

- No new Pod-3 record was supplied to Pod 5 during Round 1; the generic certificate format (w11) and compiler (w10) are ready for Round-2 instantiation.
- Concrete Pod-1 rational dual Farkas data and Pod-2 exact cyclotomic POVM data were not available in Round 1 (isolation); the verifier modules + export guide are ready for Round-2 kernel certification.
- Independently verified manifests are the lead no-rerun pass over copies at campaign checks/verify_lower_and_quantum.py v1.1.0; workers recorded --rerun-lean replays where present in their dirs.

## Agent summary

| agent | primary module | decls | axiom-free | axioms | manifest verified | complete | role |
|---|---|---:|---:|---|---|---|---|
| `qd-pod5` | `Pod5LeadMaster.lean` | 38 | 0 | Classical.choice, Quot.sound, propext | True | True | Lead master: full d10 M=134705 packing via exact 5-rectangle decomposition + included d5 M=367 bitmask proof; composition theorems rectPacking/rectCross/unionPacking/conflict_cat_iff; 38 axiom-audited declarations. |
| `qd-p5-w01` | `qd-p5-w01.lean` | 40 | 0 | Classical.choice, Quot.sound, propext | True | True | Generic O(M) spatial-bucket independence checker: prefix buckets, soundness AND completeness (`checker_iff_packing`), key-nearness coverage lemmas; 40 declarations. |
| `qd-p5-w02` | `qd-p5-w02.lean` | 36 | 7 | Quot.sound, propext | True | True | FULL d5 M=367 kernel certificate: 2-prefix spatial-bucket checker (49 buckets, sizes 6-9), 12,172 candidate pair checks vs 67,161 naive; soundness chain bucketCheck_sound -> Packing; 36 declarations. |
| `qd-p5-w03` | `qd-p5-w03.lean` | 41 | 3 | Quot.sound, propext | True | True | FULL d5 M=367 independent kernel certificate: base-7 bitmask conflict-ball checker (7^5 bits; 243-bit ball per point; p5FastCheck_sound), zero pair tests; 41 declarations. |
| `qd-p5-w04` | `qd-p5-w04.lean` | 30 | 3 | Classical.choice, Quot.sound, propext | True | True | FULL d6 M=1120 kernel certificate: depth-5 prefix trie, 772 buckets, 1,569 close bucket pairs, 3,223 candidate point pairs (194x reduction from 626,640); 43,416 close evaluations; 30 declarations. |
| `qd-p5-w05` | `qd-p5-w05.lean` | 17 | 0 | Classical.choice, Quot.sound, propext | True | True | FULL d6 M=1120 independent kernel certificate (alternative slice/checker implementation); see agent README for method and candidate counts. |
| `qd-p5-w06` | `qd-p5-w06.lean` | 38 | 3 | Classical.choice, Quot.sound, propext | True | True | Generic composition library for Z7^d packings: product, append/union, rectangle-pair/rectUnion, cross-free criteria, shifted product/translate; 38 declarations. |
| `qd-p5-w07` | `qd-p5-w07.lean` | 24 | 0 | Classical.choice, Quot.sound, propext | True | True | Exact d10 M=134705 structural analysis (6 atoms / 7-block refinement / 5 maximal rectangles, 204/204 standalone checks) + generic Lean rectangle-union packing theorem; 24 declarations. |
| `qd-p5-w08` | `qd-p5-w08.lean` | 19 | 3 | Classical.choice, Quot.sound, propext | True | True | Independent d10 M=134705 attempt: exact rectangle decomposition + generic transport/factor lemmas; full concrete kernel module attempt terminated exit143 at 312s wall (honestly recorded, not claimed); clean proved subset shipped. |
| `qd-p5-w09` | `qd-p5-w09.lean` | 210 | 2 | Classical.choice, Quot.sound, propext | True | True | FULL independent kernel certificate for d10 M=134705: 7 product blocks over six d5 factor sets + base-13 bitmask reflection (5 heavy kernel checks); 214 axiom-audited declarations; compile 368s wall/70.7s user; verified. |
| `qd-p5-w10` | `qd-p5-w10.lean` | 27 | 5 | Classical.choice, Quot.sound, propext | True | True | FULL d8 M=12143 bonus kernel certificate via recursive prefix-trie checker + reusable Lean certificate compiler; 27 declarations; intermediate seed below d8 threshold 12721. |
| `qd-p5-w11` | `qd-p5-w11.lean` | 88 | 43 | Classical.choice, Quot.sound, propext | True | True | Generic prefix-bucket certificate format (`Pod5.Bucket d k`, p5CertCheck) with generic soundness and complexity accounting (candidate pair bounds, 3^k neighbor keys); 88 declarations. |
| `qd-p5-w12` | `qd-p5-w12.lean` | 92 | 47 | Classical.choice, Quot.sound, propext | True | True | Cyclic boundary and canonical bucket-pair coverage library: cyc_lt_two_iff, conflict symmetry/irreflexivity, prefix gap lemmas, cycBucketPairs/candidateBucketPairs exact coverage incl. wrap; 92 declarations. |
| `qd-p5-w13` | `qd-p5-w13.lean` | 128 | 2 | Classical.choice, Quot.sound, propext | True | True | Exact rational matrix algebra core over Rat: matrices, transpose, multiplication, bilinear/quadratic forms, trace, Fubini/linearity, Gram and LDL quadratic form identities; 128 declarations. |
| `qd-p5-w14` | `qd-p5-w14.lean` | 45 | 0 | Classical.choice, Quot.sound, propext | True | True | Exact rational LDL^T/Cholesky PSD theorem: A = L D L^T, D>=0 => PSD; closure under sum/diagonal/congruence; concrete 2x2 and 3x3 kernel-checked factorizations; 45 declarations. |
| `qd-p5-w15` | `qd-p5-w15.lean` | 83 | 2 | Classical.choice, Quot.sound, propext | True | True | Exact rational Gram/sum-of-squares PSD theorem: A = B^T B => PSD via x^T A x = sum squares; rank-one/converse/congruence; concrete examples; 83 declarations. |
| `qd-p5-w16` | `qd-p5-w16.lean` | 49 | 0 | Classical.choice, Quot.sound, propext | True | True | Exact rational Farkas infeasibility theorems (equality, inequality, cone-dual forms), sum_nonneg_contradiction, PSD SDP combined form, toy inconsistent examples; 49 declarations. |
| `qd-p5-w17` | `qd-p5-w17.lean` | 68 | 2 | Classical.choice, Quot.sound, propext | True | True | Executable exact-rational symmetric PSD checker (fixed-order diagonal LDL^T with Schur complement and zero-row dropping), soundness for all symmetric matrices, PD completeness, accepted/rejected kernel examples; 68 declarations. |
| `qd-p5-w18` | `qd-p5-w18.lean` | 76 | 12 | Classical.choice, Quot.sound, propext | True | True | Executable exact rational Cholesky/LDL and Gram checker with proved soundness (`checkLDL_sound`, `checkGram_sound`, exact iff specs), kernel examples incl. singular rank-3 4x4, rejected cases; 76 declarations. |
| `qd-p5-w19` | `qd-p5-w19.lean` | 32 | 5 | Classical.choice, Quot.sound, propext | True | True | Exact SDP/Farkas infeasibility semantics: affine moment matrix trace contraction, Gram-PSD dual Y, sdp_infeasible_of_farkas(+delta), linear Farkas elimination, toy 2x2 rational SDP; 32 declarations. |
| `qd-p5-w20` | `qd-p5-w20.lean` | 99 | 5 | Classical.choice, Quot.sound, propext | True | True | Exact Q(zeta7) arithmetic core: canonical 6-coefficient field modulo Phi7, ring laws, conjugation involution, real subfield, sum-of-squares positivity, kernel identities zeta^7=1, Phi7(zeta)=0; 99 declarations. |
| `qd-p5-w21` | `qd-p5-w21.lean` | 51 | 2 | Classical.choice, Quot.sound, propext | True | True | Exact rational and complex-rational POVM/Gram checker with soundness: Gram factorization G=B^T B, conflict-edge zero, completeness sum E=I, trace orthogonality; toy code; 52 declarations. |
| `qd-p5-w22` | `qd-p5-w22.lean` | 89 | 1 | Classical.choice, Quot.sound, propext | True | True | Rational Schur-complement PSD library: block completion identity, forward/converse PSD transfer, LDL inverse/block completion, 2x2 PSD criterion (with corrected a=0 case), examples; 90 declarations. |
| `qd-p5-w23` | `qd-p5-w23.lean` | 16 | 0 | Classical.choice, Quot.sound, propext | True | True | End-to-end exact rational verifier validation: Python Fraction reference checker (20/20 selftests), Lean PSD/Cholesky/Farkas/SDP concrete fixtures (16 declarations), Pod-1 export tooling + INTEGRATION_GUIDE; verified. |

## Evidence files

- `ROSTER.json` (headcount 24)
- `LEAN_INVENTORY.json` / `LEAN_INVENTORY.md`
- `tools/verify_all.json`, `tools/verify_all_stdout.txt` (lead strict verifier pass over all manifests)
- `agents/<agent>/` for all 24 agents: primary `.lean`, `compile.log`, `axioms.log`, `exit_code.txt`, `lean_manifest.json`, `README.md`, `submission.json`, plus verifier receipts where recorded
- `agents/qd-pod5/tools/`: `gen_d10_factors.py`, `d10_factors.json`, `gen_lead_master.py`, `build_deliverables.py`, `write_report.py`