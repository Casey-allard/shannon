# Phase 51 submission — `c7-s-w1`: all2401 n15 shears from D141 n12 record

**Scope:** Phase 51, Pod S, task-222. Write scope only this directory.
**Verdict:** full2401 s∈F7⁴ n15 shear scan completed293.36s; best R_phi=.7217439711627698 at s=[0,0,0,0],D423,R2=.422840446770,RJ=.349594441602,Rfull=.033949361749,Ea4.576529394708,target2.694947024712,Cfull.065291306291. Improves prior n15 Rphi best .72638980658 but above n12 record .569253308209; no Rphi≤0. Best R2 .378597393832 at s[5,5,0,0],Rphi.771842871391. K15 rank5 hitting16806 bad0 validated. D423=3*141 exact; w3 D625 discrepancy flagged. No finite-only Θ claim.

## 1. Scan/validation

K12 D141 validated R2=.341589235681,Rphi=.569253308209,Rfull−.047301849339. All2401 s evaluated; D range403–651; all rows saved. s0 D=423 exact via D15=D12_kernel×{0,±v}=3×141. K15 rows (K12 rows|000, row5 0_12|1,2,3) rank5 hitting bad0 among16806; metrics above. w3 reported same s0 metrics but D625; our formula/validation gives423; discrepancy unresolved likely their basis/count.

## 2. Coverage/limits

All2401 s for L123,φ=(s,0,0). L-choice/φ reps have same D collection up to syndrome rescale (argued; not rescanned). No local order/sign/edit search on n15 due wrap. No Rphi<.5692533082091198/≤0; no finite-only `Theta(C7)` claim.

## 3. Files

`scripts/01_n15_shear_scan.py`; outputs `01_n15_shear_scan.json` (2401 rows),`02_validate_best_n15.json`,`summary.json`; `README.md`,`submission.md`,`submission.json`. No files outside scope; no `__pycache__`.
