# p2-w22 — PO-2 lead contrib (Round 2)

**Status: `refuted` / `killed`, `stand_down: true`.** Root checkpoint 19:20 EST
(gate v7) killed `P2-W22-MS-QUAD-47` as a Vrana spectral point; all further
PO-2 submultiplicativity search was stopped by root order.

## Proof-level kill (exact rational)

Object: `phi(G)=1/q(G)`, `q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x`.

- Exact exhaustive KKT/support enumeration (`fractions.Fraction`):
  `q(P6)=61/201`, hence `phi(P6)=201/61=3.2950819672131146...`;
  `q(Kbar_3)=1/3`, hence `phi(Kbar_3)=3`.
- Witness: `x=(61,0,49,21,21,49)/201` has `sum x=1`, `x>=0`, and
  `x^T(I+(4/7)A_{P6})x=61/201` exactly.
- **Co-homomorphism monotonicity fails:** `P6 <= Kbar_3` via the graph
  homomorphism `bar(P6) -> K3 = bar(Kbar_3)` given by colours
  `0->0, 1->0, 2->1, 3->1, 4->2, 5->2` (colour classes `{0,1},{2,3},{4,5}`);
  all 10 edges of `bar(P6)` cross colours. Also `Kbar_3 <= P6` via the
  independent set `{0,2,4}` in P6, so P6 and Kbar_3 are co-homomorphism
  equivalent and monotonicity forces equal values. Instead
  `phi(P6)-phi(Kbar_3)=18/61>0`.
- Validity `phi>=alpha` is not the failure: `alpha(P6)=3 <= 201/61`.
- Shared gate v7 on a copy of the frozen Round-1 candidate fails exactly
  `gate0.monotonicity.P6_le_Kbar_3` (non-copied reproduction under
  `runs/round2/refutation_audit/contrib/p2-w22/` gives
  `gate_version 2026-12-20-v7`, `passed: false`, only that check failed;
  `P6_le_C7` passes by exact equality `201/61=201/61`).

## Partial PO-2 findings before stand-down (finite, not proofs)

Recorded in `output.json` under `partial_po2_findings_before_stand_down`:

- No counterexample to `q(G boxtimes H) >= q(G)q(H)` at `t=4/7` was found in
  the finite screens below; this is moot after the axiom kill.
- `t`-scan gate product ratios `R=q(GH)/(q(G)q(H))` at `t=4/7`:
  `C5^2` ratio `1.069444`, `C7^2` `1.014401`, `C7 x Cbar7` `1.023896`
  (all `>1`). At `t=0.6` all still `>1`; at `t=0.62`, `C7^2` has
  `R=0.999359<1`, so the inequality is not universal in `t`.
- KKT-polished local minimum on `C7^3`: `q=61/2114`, `phi=2114/61=34.6557`
  vs `phi(C7)^3=35.7766` (passes, no violation).
- 400 random weighted-graph pairs at `t=4/7`: min ratio `1.0`, zero
  violations below `1-1e-8`.
- 64 random convex-QP graphs (`q=1/alpha`), 2080 pairs: no
  `alpha(G boxtimes H)>alpha(G)alpha(H)` found.
- Round-2 teammate `p2-w16` artifact `violation_random.npz` with saved ratio
  `0.9999999999999994` was checked exactly: it is an **equality** pair
  `A=2K1 disjoint_union P3` (`q=1/4, phi=4=alpha`) and `B` (`n=6,e=11`,
  `q=1/3, phi=3=alpha`), product `q=1/12`, `phi=12=4*3` — floating-point
  rounding false positive, not a violation.
- Even cycles `C4,C6,C8,C10` have `phi=2,3,4,5=alpha`; `C6^2` has
  `q=1/9=1/(3*3)` equality.

## Files

- `script.py` — standalone exact rational reproduction + partial-findings
  record, exits 0 in ~0.08 s; sha256
  `bb34e7108e5cdb6068b8088427521e2ab750d4384c1f2bb6ef3fea45311d9674`.
- `output.json` — exact captured output; sha256
  `0b9b229985b4a2bad4bc3838e6f67a3315fd91181f34dd3f04d1d9c4a8698beb`.
- `submission.json` — campaign status record.
- Supporting probes: `explore_round2.py` (t-scan), `explore_c7pow.py`
  (C7^3 KKT), `search_convexqp.py` (convex-QP pair screen).
- Independent refutation-audit artifact:
  `runs/round2/refutation_audit/contrib/p2-w22/` with exact `reproduce.py`,
  `output.json`, and v7 `gate_result_v7.json` on `candidate_copy/`.
- Workstream report: `runs/round2/po2_msquad/ROUND2_REPORT.{json,md}` and
  `KILL_ADDENDUM.{json,md}`.

No Round-1 artifacts were modified. No commits; no `__pycache__`.
