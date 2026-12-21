# Pod 2 — Round 2 (`pod2_d5_push`, task-30): direct discrete d=5 push M=367→368

**Tree:** `tree-cf3b9aaf4be9b9c1` · **Tasks:** `lq-pod2,lq-reallocate` · **Shared task:** `task-30`
**Scope:** `runs/round2/pod2_d5_push/` only. No git, no protected/old paths, no new workers.

Round-2 reallocation R2-2/R2-3: after the Round-1 half-grid rounding lemma
(`M_torus(d)=alpha(C7^⊠d)`, `ROUNDING_LEMMA.md` in Round 1) closed the
continuous-torus route, all 24 Pod-2 agents (lead + 23 existing workers) were
reallocated to direct discrete `Z_7^5` search for an independent set of size
`M>=368` from `seeds/d5_M367.txt` (root `368^(1/5)=3.259639438693` would
immediately beat the certified baseline `3.2588407547461085`, and
`368^2=135424>135093` would also lift d=10).

## Outcome

**No zero-conflict `Z_7^5` code with M>=368 was found. Certified baseline
unchanged (`3.2588407547461085 <= Theta(C7)`). Best exact verified code remains
M=367 (root 3.257865966783516, below baseline).**

Key exact results (details in `ROUND2_REPORT.md/json`):

- Exhaustive k=2 linear-quotient census: all 140,050 planes H<=F7^5, 97,240
  valid; |F| in [122,228]; greedy max |I|=7 (M=343); no M=392; exact alpha=8
  (M=392) remains open on saved greedy-7 planes.
- k=3 quotient family closed: all 140,050 subspaces, 1,920 valid, quotient
  saturated alpha=1 -> every k=3 coset-union code M=343.
- k=1 lines: all 2,801 -> 2,680 valid; greedy/ILS best |I|=39 (M=273), need 53.
- alpha(C7^5)<=401 (vartheta^5 in (401,402)); integer window [368,401].
- Exact local obstructions of the seed: no r-removal/(r+1)-insertion for r<=4;
  K=1/K=2 pools exact 367; K=3 pool MILP undecided (LP gain bound 5.954);
  exact 1/2-slice and many window optima equal seed count; 14+ distinct 367
  codes verified, all maximal with 0 addable vertices.
- Full-graph clique MILP LP optimum 525.21875, no incumbent before time limit.

## Layout

- `ROUND2_ROSTER.json` — headcount 24 (1 lead + 23 workers reallocated).
- `ROUND2_REPORT.json` / `ROUND2_REPORT.md` — member ledger, exact results,
  witness ledger summary, blockers.
- `ROUND2_WITNESS_LEDGER.json`, `ROUND2_SHA256SUMS.txt` — SHA-256 and exact
  both-method verification for every witness/control JSON (34 files: 19
  candidate witnesses verified ok, 15 intentional fixture/control files).
- `tools/pod2_exact.py`, `tools/build_reports_r2.py`.
- `agents/<name>/` — per-member submission.json, README.md, scripts, outputs.

Hygiene: compiled Mach-O binaries `agents/lq-p2-w08/sa_d5` and
`agents/lq-p2-w16/d5_ils_tmp` were deleted (sources kept); no `__pycache__`,
`.pyc`, or compiled artifacts remain.
