# Pod L — PHASE 13 RESULTS: m=4 quotient α intervals closed — five exact, one {14,15}; no 16-set

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-109` (`solve-p13-l`).
**Phase-13 dir:** `runs/phase13/pod_l_lower/`.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- **All six requested m=4 quotient graphs closed** (no α(C7⁴)=108 input;
  direct exact MILP/B&B certificates only):
  - **α=15 exact:** `(1,1,1,3)` deg78, `(1,1,1,2)` deg72 (verified15-sets +
    no-16 infeasibility certificates; previously [15,16]).
  - **α=14 exact:** `(0,1,2,3)` deg80, `(1,1,2,2)` deg76, `(0,1,1,3)`
    deg74 (direct HiGHS MILP kOptimal; previously [14,16]).
  - **14≤α≤15:** `(0,1,1,2)` deg68 (verified14-set; no-16 infeasibility ⇒
    α≤15; upper improved from16 to15; no15-set found).
  - **No 16-set exists in any of the six** (four w1 no-16 kInfeasible
    certificates + two w3 exact14 kOptimal certificates).
- **Correction/retraction:** `α(C7⁴)=108` is **only a lower bound**;
  authoritative record is `108≤α(C7⁴)≤112` (Lean upper114).
  **Prior Phase-12 upper15 via "exact108" is RETRACTED**
  (`P12-CORR-ALPHA108`). The upper16 came from lift + certified α(C7⁴)≤112.
  Phase13 certificates do not use α(C7⁴).
- **Theta-tightness of Q_H open**; finite exact α values are finite gaps
  only. No finite-only Θ claim; corridor unchanged
  `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.

---

## 1. Final alpha table (six requested graphs)

| H | deg | Phase12 | **Phase13 certified** | witness | exact upper certificate |
|---|---:|---|---|---|---|
| (1,1,1,3) | 78 | [15,16] | **15 exact** | 15-set w1/w5 | w1 no-16 **kInfeasible**148.4s,5629 nodes (264 free,8640 edges) |
| (1,1,1,2) | 72 | [15,16] | **15 exact** | 15-set w1/w5 | w1 no-16 **kInfeasible**244.9s,26301 nodes (270 free,8280 edges) |
| (0,1,2,3) | 80 | [14,16] | **14 exact** | 14-set w3 | w3 MILP **kOptimal**, inc14=ub14,gap0,128.3s |
| (1,1,2,2) | 76 | [14,16] | **14 exact** | 14-set w3 | w3 MILP **kOptimal**, inc14=ub14,gap0,347.4s; w1 no-16 kInfeasible85.2s |
| (0,1,1,3) | 74 | [14,16] | **14 exact** | 14-set w4 | w4 MILP **kOptimal**,inc14,120.3s |
| (0,1,1,2) | 68 | [14,16] | **14≤α≤15** | 14-set w4 (lead re-verified) | w1 no-16 **kInfeasible**149.0s,32594 nodes (274 free,8094 edges) |

(Phase-12 `(1,1,2,3)` deg80 already exact15 by w3 MILP kOptimal78.3s; outside
this six-graph list.)

### Direct certificate details

- **w1 no-16 feasibility formulation:** fix `x_0=1` by vertex-transitivity
  (translations act regularly); restrict to allowed non-neighbours of0
  (264/270/266/274 free vertices); edge constraints `x_u+x_v≤1`; cardinality
  `Σ_{free} x ≥15`; objective0; HiGHS 8 threads. `kInfeasible` means no
  independent set of size16 containing vertex0, hence none anywhere (every
  size16 set can be translated to contain0). Certificates:
  `members/c7-l-w1/outputs/no16_{1113,1112,1122,0112}.json` +
  `infeas_*.txt`. Stale buggy flat-model outputs (`alpha=0 kOptimal`)
  deleted.
- **w3/w4 direct maximization MILP:** 343 binary vars, edge constraints,
  `x_0=1`, HiGHS; `kOptimal` with incumbent=dual bound gives exact alpha.
  w3 `members/c7-l-w3/outputs/{phase13_final.json,alpha_quotients.json,
  alpha_index3.log,alpha_index4.log}`; w4 `members/c7-l-w4/outputs/
  {phase13_final.json,deg74_result.json,deg68_result.json,deg68.log}`.
- **Lead:** initial MILP had malformed additive rows (received α=0/343
  all-vertex garbage; w2 flagged; `outputs/alpha_...` invalid removed).
  Fixed script (`scripts/alpha_milp.py`, proper starts, lower=-inf) and
  verified valid14-set for deg78 (bad_pairs0) in25s; not used for exact
  values. Lead also re-verified w4 deg68 14-set and w1 deg78 15-set on own
  graphs (0 conflicts).

---

## 2. Retraction / correction record

- **`P12-CORR-ALPHA108`:** α(C7⁴)=108 is **not exact**; only
  `108≤α(C7⁴)≤112` is established (Lean upper114). Therefore Phase12's
  "α(Q_H)≤15 for all Q_H via 7m≤α(C7⁴)=108" was **invalid and retracted**.
  Correct upper from lift is `m≤floor(112/7)=16`, which is why Phase13
  started with intervals [15,16]/[14,16]. Phase13 replaces those with
  direct MILP/B&B certificates independent of any α(C7⁴) exact value.
- Phase12 exact α=15 for `(1,1,2,3)` deg80 came from direct w3 HiGHS
  `kOptimal` (not from α(C7⁴)) and remains valid.
- Lead Phase13 invalid model output removed; fixed model result (valid
  14-set deg78) is consistent, not used as upper certificate.
- No other retractions.

---

## 3. Lifts / consequences

- Verified15-sets lift to **105-word codes in C7⁴**, rate
  `105^{1/4}=3.201085873`; verified14-sets →98-word codes rate
  `3.146346284`; both below certified3.2588407547. No Θ lower improvement.
- A 16-set would lift to112 words; no16 exists in any of the six by the
  direct certificates above. No claim about α(C7⁴) exact value is made.
- Finite exact values `α(Q_H)=14/15` are **finite gaps** below
  `θ(Q_H)=17.307456` (Lovász-tight six) / θ′ etc; they do not prove
  `Θ(Q_H)<θ(Q_H)` or any Θ(C7) strictness.
- One-way conditional retained: if `Θ(Q_H)=θ(Q_H)` for an independent line H,
  lift gives `Θ(C7)^4≥7Θ(Q_H)=θ(C7)^4` ⇒ `Θ(C7)=θ(C7)`; converse not proved.
- Corridor unchanged; no finite-only Θ claim. `Q_H²` not attempted.

---

## 4. Claim ledger (Phase 13)

| # | claim | status | evidence |
|---|---|---|---|
| P13-1 | α(1,1,1,3)=15 exact | exact (lower15 + no16 kInfeasible148.4s) | w1 `no16_1113.json`,`witness15_1113.json`; w5 |
| P13-2 | α(1,1,1,2)=15 exact | exact (lower15 + no16 kInfeasible244.9s) | w1 `no16_1112.json`,`witness15_1112.json`; w5 |
| P13-3 | α(0,1,2,3)=14 exact | exact MILP kOptimal14 128.3s | w3 `phase13_final.json` |
| P13-4 | α(1,1,2,2)=14 exact | exact MILP kOptimal14 347.4s; w1 no16 kInfeasible85.2s | w3 `phase13_final.json`; w1 `no16_1122.json` |
| P13-5 | α(0,1,1,3)=14 exact | exact MILP kOptimal14 120.3s | w4 `deg74_result.json` |
| P13-6 | 14≤α(0,1,1,2)≤15 | lower14 verified w4 (lead re-verified); upper15 w1 no16 kInfeasible149.0s; no15 found | w1 `no16_0112.json`; w4 `deg68_result.json` |
| P13-7 | no16-set in any six | w1 four no16 kInfeasible + w3 two exact14 | above |
| P13-8 | α(C7⁴)=108 retracted; only108≤α≤112; Phase12 upper15 via108 invalid | correction recorded | w2 README; PHASE13_RESULTS §2 |
| P13-9 | theta-tightness Q_H open; finite values finite only; no finite-only Θ claim; corridor unchanged; lifts105/98 below3.2588407547 | open/conditional | this report |

---

## 5. Remaining blockers / next steps

1. **deg68 `(0,1,1,2)` remains {14,15}:** find a 15-set or prove α≤14
   (no-15 feasibility / exact MILP/B&B).
2. **Theta-tightness** of six Lovász-tight quotient graphs `Θ(Q_H)=θ(Q_H)`
   open; one-way implication to Θ(C7)=θ(C7); all-n quotient route open.
3. **`Q_H²`** and theta-rate codes; no finite-only Θ claim.
4. α(C7⁴) exact value remains open between108 and112; not used here.

**Bottom line.** Phase13 closes all six requested intervals by direct
certificates: **15 exact (two), 14 exact (three), {14,15} (one)**; no16-set
in any. Prior α(C7⁴)=108-based upper15 retracted. Theta-tightness remains
open; no finite-only Θ claim.
