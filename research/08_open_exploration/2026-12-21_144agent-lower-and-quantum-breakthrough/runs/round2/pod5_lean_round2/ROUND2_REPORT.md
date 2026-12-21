# Pod 5 Round-2 report — R2-7 Lean cleanup and intermediate-record formalization

Timeline `tree-cf3b9aaf4be9b9c1` · tasks `lq-pod5,lq-reallocate` · shared `task-34`

## Executive summary

- **part_a_clean_24_modules**: COMPLETE: 24/24 clean Round-2 agent dirs; 24/24 strict v1.1.0 manifests accepted by checks/verify_lower_and_quantum.py (lead no-rerun pass; workers' recorded --rerun-lean results attached in agent dirs); 0 forbidden static hits; 0 #eval lines in primaries; Init-only imports; axiom union subset of allowed.
- **w23_manifest_fix**: COMPLETE: manifest now lists source declaration Pod5.p5FloorLemma_indep' (single prime); double-prime parser artefact absent.
- **eval_receipts**: COMPLETE: w12,w14,w15,w18 primary modules have all #eval lines removed and moved verbatim to diagnostics/eval_receipts.lean (not in manifest, labelled non-proof diagnostics).
- **master_torus_blowup**: RETAINED: lead Pod5Master.lean, w11 and w20 retain the torus blow-up theorem with allowed axioms.
- **intermediate_records**: PARTIAL / NOT COMPLETED IN ROUND-2 LEAN: exact Python verification of d6 M1119/M1120 from Round-1 is on record (SYNC_01.md, both pass both exact methods; intermediate only, below baseline M>=1198), but no kernel Lean certificate was completed before the Round-2 wrap-up order halted new Lean modules. Analysis and timing plan recorded in witness_d6/STATUS.md and witness_d6/PLAN_AND_PREFIX_MEASUREMENTS.md. No Lean theorem is claimed for M1119/M1120.
- **w18_367**: NOT CLAIMED: lq-p5-w18 primary retains only the honest 100-point kernel subset p5SeedD5Sub_packing (plus checker soundness/support lemmas); full 367-point decide remains unproved; #eval receipts moved to diagnostics and are not proofs.
- **verification_summary**: {'accepted_as_certificate': 24, 'checked': 24, 'failed': 0, 'passed': 24}

## Part A totals

- `agent_dirs`: 24
- `complete_agents`: 24
- `primary_modules`: 24
- `declarations_printed`: 391
- `unique_declarations`: 350
- `axiom_free_declarations`: 68
- `axiom_union`: ['Classical.choice', 'Quot.sound', 'propext']
- `forbidden_static_hits`: 0
- `imports_non_init`: 0
- `primary_eval_lines`: 0
- `shared_verifier`: {'accepted_as_certificate': 24, 'checked': 24, 'failed': 0, 'passed': 24}
- `w23_single_prime_present`: True
- `w23_double_prime_present`: False

## Part B — d6 intermediate records M1119/M1120

Exact Python candidates (from Round-1 Pod 1, accepted by SYNC_01):
- `d=6 M=1119` — `runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1119.json` sha256 `53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e`; intermediate record; below certified baseline threshold M>=1198
- `d=6 M=1120` — `runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1120.json` sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`; new intermediate integer record (+2 over 1118); below baseline threshold M>=1198

Lean kernel certificates: **none produced** in Round 2 (wrap-up order halted new Lean modules).

Blockers / prepared analysis:
- Round-2 wrap-up order (stop launching new Lean modules) halted Part B at design/measurement stage.
- Measured kernel decide cost ~1.75 ms/pair (M1120 prefix-150 benchmark: 19.6 s user/11,175 pairs; M1120 has 626,640 unordered pairs -> ~18 min CPU naive).
- Pruning design prepared: M1120 334 first-3-coordinate buckets, 47,672 candidate unordered pairs; M1119 330 buckets, 47,360 candidate pairs; generic bucket-checker soundness module not implemented.

No Lean theorem is claimed for M1119/M1120 in Round 2. The Round-1 exact Python verification remains the only evidence for these intermediate candidates.

## Files

- `ROSTER.json`
- `LEAN_INVENTORY.json`
- `LEAN_INVENTORY.md`
- `ROUND2_REPORT.json`
- `ROUND2_REPORT.md`
- `tools/verify_final.json`
- `agents/<24 dirs>/`
- `witness_d6/STATUS.md`
- `witness_d6/PLAN_AND_PREFIX_MEASUREMENTS.md`

## Agent summary

| agent | primary | decls | axioms | strict verifier ok | errors |
|---|---|---:|---|---|---|
| `lq-pod5` | Pod5Master.lean | 32 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w01` | lq-p5-w01.lean | 10 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w02` | lq-p5-w02.lean | 17 | Quot.sound, propext | True | none |
| `lq-p5-w03` | lq-p5-w03.lean | 13 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w04` | lq-p5-w04.lean | 13 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w05` | lq-p5-w05.lean | 10 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w06` | lq-p5-w06.lean | 6 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w07` | lq-p5-w07.lean | 6 | Quot.sound, propext | True | none |
| `lq-p5-w08` | lq-p5-w08.lean | 11 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w09` | lq-p5-w09.lean | 12 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w10` | lq-p5-w10.lean | 12 | Quot.sound, propext | True | none |
| `lq-p5-w11` | lq-p5-w11.lean | 19 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w12` | lq-p5-w12.lean | 36 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w13` | lq-p5-w13.lean | 32 | none | True | none |
| `lq-p5-w14` | lq-p5-w14.lean | 14 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w15` | lq-p5-w15.lean | 2 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w16` | lq-p5-w16.lean | 17 | Quot.sound, propext | True | none |
| `lq-p5-w17` | lq-p5-w17.lean | 24 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w18` | lq-p5-w18.lean | 10 | Quot.sound, propext | True | none |
| `lq-p5-w19` | lq-p5-w19.lean | 16 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w20` | lq-p5-w20.lean | 21 | Classical.choice, Quot.sound, propext | True | none |
| `lq-p5-w21` | lq-p5-w21.lean | 25 | propext | True | none |
| `lq-p5-w22` | lq-p5-w22.lean | 20 | Quot.sound, propext | True | none |
| `lq-p5-w23` | lq-p5-w23.lean | 13 | Quot.sound, propext | True | none |
