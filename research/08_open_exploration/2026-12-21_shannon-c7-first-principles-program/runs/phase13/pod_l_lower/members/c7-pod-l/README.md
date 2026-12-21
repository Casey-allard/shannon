# c7-pod-l — Phase 13 lead member: closed m=4 quotient α intervals (direct exact certificates)

**Role:** lead `c7-pod-l` (same 6 roster: lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-109` (`solve-p13-l`).
**Phase-13 dir:** `runs/phase13/pod_l_lower/`.

## Result (no α(C7⁴)=108 assumption; direct MILP/B&B certificates only)

All six requested quotient graphs closed to intervals of length ≤1 (five
exact, one bracket {14,15}); **no 16-set exists in any of them**.

| H | deg | earlier | Phase-13 certified result | certificate |
|---|---:|---|---|---|
| (1,1,1,3) | 78 | [15,16] | **α=15 exact** | w1 no-16 feasibility HiGHS **kInfeasible**,264 free vertices,8640 edges,148.4s,5629 nodes; verified15-set (w1/w5) |
| (1,1,1,2) | 72 | [15,16] | **α=15 exact** | w1 no-16 feasibility **kInfeasible**,270 free,8280 edges,244.9s,26301 nodes; verified15-set (w1/w5) |
| (0,1,2,3) | 80 | [14,16] | **α=14 exact** | w3 direct MILP maximize Σx, x0=1: **kOptimal inc14 ub14 gap0**,128.3s, witness14 |
| (1,1,2,2) | 76 | [14,16] | **α=14 exact** | w3 direct MILP **kOptimal inc14 ub14 gap0**,347.4s, witness14; w1 no-16 kInfeasible85.2s also |
| (0,1,1,2) | 68 | [14,16] | **14≤α≤15** | verified14-set (w4; lead re-verified); w1 no-16 **kInfeasible**,274 free,8094 edges,149.0s,32594 nodes ⇒α≤15; no15-set found |
| (0,1,1,3) | 74 | [14,16] | **α=14 exact** | w4 direct MILP **kOptimal inc14**,120.3s, witness14 verified |

(Phase-12 `(1,1,2,3)` deg80 already exact15 by w3 HiGHS kOptimal78.3s; not
in this six-graph list.)

- **No 16-set in any of the six** (w1 four no-16 infeasibility certificates
  + w3 two exact14 certificates). Thus the upper16 coming from
  α(C7⁴)≤112 lift is improved to ≤15 or exact14 by direct certificates.
- **Key correction (w2 audit):** `α(C7⁴)=108` is **only a lower bound**;
  authoritative record is `108≤α(C7⁴)≤112` (Lean upper114). The prior
  Phase-12 upper15 via "exact108" was invalid and is **RETRACTED**
  (`P12-CORR-ALPHA108`). Phase13 uses no α(C7⁴) input.
- **Lifts:** verified15-sets lift to105-word C7⁴ codes rate3.201085873;
  14-sets→98-word codes rate3.146346284; below certified3.2588407547. No
  Θ lower improvement. A 16-set would lift to112 words; none exists in the
  six graphs by the above certificates.
- **Lead Phase13 MILP:** initial model had malformed additive rows
  (reported α=0/343 all-vertex bug); fixed with proper starts/lower=-inf
  and verified a valid 14-set for deg78 (bad_pairs0) in25s. This is not
  used for final exact values; w1/w3/w4 certificates are authoritative.
- **Theta-tightness open:** finite exact α values (14/15) are finite gaps
  only; `Θ(Q_H)=θ(Q_H)` unproved; no finite-only Θ claim; corridor
  unchanged `3.2588407547461085≤Θ(C7)≤3.3176672073940954`.

## Files

`scripts/alpha_milp.py` (fixed model), `outputs/alpha_1113.log`,
`outputs/alpha_1_1_1_3.json` (valid14-set, bad_pairs0) etc. Worker
certificates: w1 `outputs/no16_{1113,1112,1122,0112}.json` + `infeas_*.txt`;
w3 `outputs/phase13_final.json`; w4 `outputs/phase13_final.json`.
All binaries deleted; only phase13 dir written.
