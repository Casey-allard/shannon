# Pod L — PHASE 13 POD REPORT: m=4 quotient α intervals closed (5 exact, one {14,15}); no 16-set

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-109` (`solve-p13-l`).
**Phase-13 dir:** `runs/phase13/pod_l_lower/`.
**Full report:** `PHASE13_RESULTS.md`; blocker: `BLOCKER.md`; ledger:
`LEDGER.md`; roster: `ROSTER.json`; machine report: `POD_REPORT.json`.

## Executive verdict

All six requested m=4 quotient graphs closed by **direct exact MILP/B&B
certificates**, with **no α(C7⁴) input**:

| H | deg | result |
|---|---:|---|
| (1,1,1,3) | 78 | **α=15 exact** |
| (1,1,1,2) | 72 | **α=15 exact** |
| (0,1,2,3) | 80 | **α=14 exact** |
| (1,1,2,2) | 76 | **α=14 exact** |
| (0,1,1,3) | 74 | **α=14 exact** |
| (0,1,1,2) | 68 | **14≤α≤15** |

**No 16-set exists in any of the six.** A 16-set would lift to112 words in
C7⁴; independent certificates exclude it without assuming α(C7⁴)=108.

## Certificates

- **w1 no-16 feasibility MILP:** fix `x_0=1` by vertex-transitivity; allowed
  non-neighbours of0; edge constraints; `Σfree x≥15`; objective0; HiGHS8
  threads. **kInfeasible:** `(1,1,1,3)`148.4s,5629 nodes (264 free,8640
  edges); `(1,1,1,2)`244.9s,26301 nodes (270 free,8280 edges);
  `(1,1,2,2)`85.2s,4649 nodes; `(0,1,1,2)`149.0s,32594 nodes.
  `members/c7-l-w1/outputs/no16_*.json`, `infeas_*.txt`.
- **w3 direct MILP kOptimal:** `(0,1,2,3)` deg80 α=14 exact128.3s inc=ub14
  gap0; `(1,1,2,2)` deg76 α=14 exact347.4s inc=ub14 gap0.
  `members/c7-l-w3/outputs/{phase13_final.json,alpha_quotients.json}`.
- **w4 direct MILP kOptimal:** `(0,1,1,3)` deg74 α=14 exact120.3s witness14.
  `deg68` optimization timed out300s but incumbent14 witness; w1's no-16
  proof gives upper15, so 14≤α≤15.
- **w5:** bitset ILS recovered15-sets for `(1,1,1,3)` and `(1,1,1,2)`;
  best14 for other four; no16; lifts105/98 verified; B&B upper attempts
  timed out.
- **w2:** audited all witnesses conflict-free; flagged lead invalid flat
  MILP; established α(C7⁴) correction; symmetry data.
- **Lead:** invalid malformed flat MILP removed; fixed model verified valid
  14-set for deg78 (bad_pairs0,25s); re-verified w4 deg68 14-set and w1
  deg78 15-set on own graphs; not used as exact upper certificate.

## Correction/retraction

**`P12-CORR-ALPHA108`:** `α(C7⁴)=108` is only a lower bound; authoritative
`108≤α(C7⁴)≤112` (Lean upper114). Prior Phase-12 upper15 via "exact108"
was invalid and is **RETRACTED**; lift only gives m≤16. Phase13 certificates
are independent of α(C7⁴). Phase12 direct `(1,1,2,3)` deg80 exact15 by w3
MILP kOptimal78.3s remains valid.

## Theta context

Theta-tightness `Θ(Q_H)=θ(Q_H)=17.307456` open for six Lovász-tight graphs;
finite exact14/15 or [14,15] are finite gaps only. One-way conditional:
`Θ(Q_H)=θ(Q_H)` ⇒ lift ⇒ `Θ(C7)=θ(C7)`; converse unproved. Lifts105/98
words rates3.201085873/3.146346284 below3.2588407547; no Θ lower improvement.
Corridor unchanged `3.2588407547461085≤Θ(C7)≤3.3176672073940954`; no
finite-only Θ claim. α(C7⁴) exact remains open108–112; Q_H² open.

## Deliverables

Root: `PHASE13_RESULTS.md`,`BLOCKER.md`,`LEDGER.md`,`ROSTER.json`,
`POD_REPORT.md/json`; members c7-pod-l,c7-l-w1..w5: README, submission,
scripts/outputs. No binaries/pycache/scratch.

## Status

Phase13 complete. **Only remaining alpha bracket:** deg68
`(0,1,1,2)∈{14,15}`. Theta-tightness/asymptotic open; no finite-only Θ claim.
