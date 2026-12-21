# Pod L — PHASE 13 RESULT/BLOCKER: m=4 quotients closed (5 exact, one {14,15}); no16; theta-tightness open

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-109`.

## Final intervals (direct MILP/B&B; no α(C7⁴) assumption)
| H | deg | result |
|---|---:|---|
| (1,1,1,3) | 78 | **α=15 exact** (verified15-set; w1 no-16 kInfeasible148.4s,5629 nodes) |
| (1,1,1,2) | 72 | **α=15 exact** (verified15-set; w1 no-16 kInfeasible244.9s,26301 nodes) |
| (0,1,2,3) | 80 | **α=14 exact** (w3 MILP kOptimal inc14=ub14 gap0,128.3s) |
| (1,1,2,2) | 76 | **α=14 exact** (w3 MILP kOptimal14,347.4s; w1 no-16 kInfeasible85.2s) |
| (0,1,1,3) | 74 | **α=14 exact** (w4 MILP kOptimal14,120.3s) |
| (0,1,1,2) | 68 | **14≤α≤15** (verified14; w1 no-16 kInfeasible149.0s,32594 nodes; no15 found) |

No16-set exists in any of the six. w3's `(1,1,2,3)` deg80 exact15 (Phase12
direct MILP kOptimal78.3s) remains outside this six list.

## Correction/retraction
`α(C7⁴)=108` is only a lower bound; authoritative `108≤α(C7⁴)≤112` (Lean
upper114). Prior Phase12 upper15 via "exact108" is **retracted**
(`P12-CORR-ALPHA108`); lift only gives m≤16. Phase13 certificates use no
α(C7⁴) input.

## Certificates
- w1: `members/c7-l-w1/outputs/no16_{1113,1112,1122,0112}.json`, `infeas_*.txt`;
  feasibility MILP fix x0=1, allowed nonneighbours (264/270/266/274 free),
  edge constraints, Σfree x≥15, objective0, 8 threads; kInfeasible.
- w3: `members/c7-l-w3/outputs/{phase13_final.json,alpha_quotients.json,alpha_index3.log,alpha_index4.log}`.
- w4: `members/c7-l-w4/outputs/{phase13_final.json,deg74_result.json,deg68_result.json}`.
- w2 audit: `members/c7-l-w2/README.md` (α(C7⁴) correction; witness verification).
- w5: bitset ILS best15 for deg72; 14 others; no16; lifts105/98 verified.
- Lead invalid initial flat MILP (α=0/343 bug) removed; fixed model verified
  valid14-set deg78 (bad_pairs0) in25s, not used for exact values.

## Remaining
1. **deg68 (0,1,1,2) ∈{14,15}:** find15-set or prove α≤14 (no-15
   feasibility/exact MILP/B&B).
2. **Theta-tightness Θ(Q_H)=θ(Q_H)** open for six Lovász-tight graphs;
   one-way conditional to Θ(C7)=θ(C7); Q_H²/asymptotic open.
3. α(C7⁴) exact remains open108–112; not used here.
4. Lifts105/98-word rates3.201085873/3.146346284 below3.2588407547; no Θ
   lower improvement; finite alpha values are finite gaps only.

No finite-only Θ claim; corridor unchanged `3.2588407547461085≤Θ(C7)≤3.3176672073940954`.
