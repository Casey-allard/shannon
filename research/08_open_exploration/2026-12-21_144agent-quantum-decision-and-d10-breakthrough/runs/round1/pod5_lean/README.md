# Pod 5 Round-1 — Lean 4.32.2 O(M) bucket certificates & exact rational Farkas verifier

Campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough` · shared task `task-39` · tree `tree-a7e8c2de89848c9d`.

- 24/24 agents delivered (26 primary modules? no: 24 primary modules), strict v1.1.0 lean_module manifests verified.
- **FULL kernel certificates:** d5 M=367 (w02 bucket, w03 bitmask, lead included), d6 M=1120 (w04 trie, w05 alt), d10 M=134705 (lead 5-rectangle decomposition; w07 structure/rect-union; w08/w09 independent attempts), d8 M=12143 bonus (w10 trie).
- **Generic O(M) checker/theory:** w01, w06, w07, w11, w12.
- **Exact rational Farkas/PSD verifier interface:** w13–w23 (rational matrix algebra, LDL^T/Cholesky/Gram PSD, executable checkers, Farkas/SDP infeasibility, Schur complements, Q(zeta7), POVM Gram checker, end-to-end validation + Pod-1 export guide).
- Honest scope: all certified finite seeds are intermediate records below baseline-beating thresholds; no corridor move; no concrete Pod-1 dual / Pod-2 POVM was available to certify in Round 1.

See `POD_REPORT.md` / `POD_REPORT.json`, `LEAN_INVENTORY.md` / `.json`, `ROSTER.json`, and `agents/<name>/`.
