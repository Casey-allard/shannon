# Pod L — PHASE 12 LEDGER

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:**
`tree-6be26c8968d658d3`, `task-106`.

| id | claim | facts | checks | blocker | status |
|---|---|---|---|---|---|
| P12-01 | line classification | 400 projective lines;360 independent; Aut(D4)=B4 order384;8 orbits sizes24,48,48,32,32,32,48,96 | lead enumeration; w1/w2/w5 agree | — | **EXACT** |
| P12-02 | theta types | Lovász θ=θ(C7)^4/7=17.307456172184565 for SIX orbits; Schrijver θ′ tight for FIVE (deg68 θ′=17.180196; deg74 θ′=15.367025; deg62 θ=11.006916) | lead/w2 calibrated Cayley LP; w1 theta_delsarte=θ′; w5 | — | **EXACT LP/reconciliation** |
| P12-03 | universal alpha upper | lift m-set→7m code C7^4; retained exact α(C7^4)=108 ⇒ m≤15 all Q_H; no16/17 | w1/w5; phase0 CALIBRATION | α(C7^4)=108 retained input | **PROVED given known input** |
| P12-04 | exact α=15 | (1,1,2,3) deg80: w3 MILP kOptimal15 78.3s; (1,1,1,3) deg78: w1 verified15 set (lead re-verified); (1,1,1,2) deg72: w1/w5 verified15; upper15 lift | w3/w1/w5/lead | — | **EXACT 3 graphs** |
| P12-05 | bracket {14,15} | (0,1,2,3) deg80 lower14 w1/w4/w5; (1,1,2,2) deg76 lower14 w1/w5; (0,1,1,2) deg68 lower14 w4 (lead re-verified); upper15 lift; no15 found | w1/w4/w5 | no15/no upper14 | **certified bracket 3 graphs** |
| P12-06 | non-tight types | deg62 θ11.006916 (w4/w1 α10 exact); deg74 θ16.576864 (α not exhaustively computed) | w2/w4 | not task focus | **theta exact; alpha partial** |
| P12-07 | lifts | 15-set→105-word C7^4 rate3.201085873; 14→98-word rate3.146346284; below3.2588407547 | w1/w5 `verify_lifts`/witness | no Θ lower improvement | **EXACT finite** |
| P12-08 | theta-tightness | Θ(Q_H)=θ(Q_H)=17.307456 OPEN for six; finite α15/[14,15] finite gap only; one-way Θ(Q_H)=θ(Q_H)⇒Θ(C7)=θ(C7); corridor unchanged | this report | open | **OPEN/conditional** |
| P12-09 | Q_H² | not attempted (no16/17 witness, no theta-rate signal) | scope | — | **NOT ATTEMPTED** |

## Summary
- **New exact:** Lovász-tight count six (five θ′-tight); α=15 exact for three quotient graphs; α∈[14,15] for three; universal upper15 via α(C7⁴)=108 lift.
- **Open:** three alpha brackets; theta-tightness Q_H; Q_H²/asymptotic Θ(C7).
- **Bottom line:** no finite-only Θ claim; corridor unchanged.
