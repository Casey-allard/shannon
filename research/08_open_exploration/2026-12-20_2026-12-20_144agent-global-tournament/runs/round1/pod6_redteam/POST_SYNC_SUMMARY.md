# Pod 6 post-sync audit summary (task-6)

- Hard-sync snapshot: `sync_snapshot.json` (126,933 files across 6 pods; taken before audit; byte hashes recorded).
- Gate at audit time: `2026-12-20-v6`, sha256 `d09b9a486826ac874b250b327030e2d8da8f55198d1dd5517b805c4cfc5f1396`, selftest 16/16.
- Candidate audit: `sync_audit_v6.py` → `sync_audit_results.json` / `.stdout.txt` (135 candidates: Pod1 24, Pod2 94, Pod3 17).
  - Fresh-process shared-v6 gate rerun for every candidate; independent v6 reimplementation agreed 135/135; deterministic 135/135; 0 mismatches.
  - Formal passes: 34 (Pod1 3, Pod2 18, Pod3 13); **proof-verified survivors: 0**.
  - Stale shipped gate records: Pod1 20, Pod2 0, Pod3 17.
- Witness/Lean audit: `sync_witness_lean_audit.py` → `sync_witness_lean_results.json` / `.stdout.txt`.
  - Pod4: d6 M=1118 two distinct sets (0 conflicts; intersection 718, union 1518), d8 M=12143/12119/12111 (0 conflicts), periodic d8 M=10633 (H order 49 rank 2, 217 cosets), flat d4..d7 witnesses (0 conflicts; max non-DC |F|/M 0.3479/0.2720/0.1518/0.1491; 0 modes >0.5M), slice counterexamples (6 empty 1D slices each), linear rank witnesses verified in `sync_extra_linear_check.py` → `sync_extra_linear_results.json`.
  - Pod5: 25/25 compiled Lean files pass static+log audit; 262 axiom checks, allowed axioms only; 0 forbidden tokens; 329 theorem+lemma declarations (411 all decls); 3 staging build logs `build_exit=0`.
- Campaign-root deliverables written (authorized by root hard-sync signal):
  - `../../../SYNC_01.md` (only the four required sections)
  - `../../../SYNC_01.json` (machine-readable counts/verdicts/paths; survivors `[]`)
  - `../../../MASTER_OBSTRUCTION_MAP_APPEND_01.md` (reviewed errata/refutations/candidate kills only; master map not edited)
- Master map / other pods' candidate files were not modified; no commits/pushes were made.
