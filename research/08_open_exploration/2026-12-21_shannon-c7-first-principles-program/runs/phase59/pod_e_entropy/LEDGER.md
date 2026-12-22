# LEDGER (Phase 59) - Pod E, task-236

| ID | Item | Results | Status |
| :--- | :--- | :--- | :--- |
| F1 | COMPLETE full scan | w1 C++8 chunks all58825 canonical≡117649;58825 unique rows missing0/extra0; SHA256 8ce28bce...3f3b1a; wall~100s~590rows/s; w5 PASS7/7 full audit independent canonical set/symmetry pairs/recompute. | COMPLETE; no below |
| E1 | extrema | Rphi min1.0118562452516464 at s0,D5043,R2.604154186391364,RJ.486510357363961,Rfull−.013037673952662 (w5 independent match<5e−13); max1.4695540215336331,mean1.308104759507032,median1.313593247403579. R2 min.5397811456906769 at s(1,2,5,0,0,0),D5945,Rphi1.0980035482345922,RJ.4022549251178411,Rfull−.17562828389489438; R2 max1.088406851537826; all R2>0. D range4723–9873,268 values; RJ .39280662564–.78201519875; Rfull −.62935521133–−.013037673953. | global min s0 baseline; above n18 record .859365582298/n9 |
| C1 | counts/hist | below n18=0,below n9=0,Rphi≤0=0,R2≤0=0,below s0=0. Hist [1.0,1.1):21;[1.1,1.2):3714;[1.2,1.3):23268;[1.3,1.5):31822;none<1.0. | no improvement/counterexample |
| A1 | independent/audit | w2 checkpoint44000/58825 rows subset of w1 canonical agrees all44000 common D0 mismatch,maxdiff<1.1e−12,best s0; w2 full complete agrees. w4 early audit blocked before dumps superseded; MITM samples Rphi grid artifact no below. w3 theory correct. w5 PASS7/7 docs. | independent partial agrees; full audited complete |

Verdict: FULL117649 F7^6 shear family exhausted; global min s0 baseline1.0118562452516464, no shear below n18 record .859365582298/n9 .429682791149/≤0; no shear/counterexample. Absolute n21 record .998936099358 outside this family. Corridor unchanged; EOH out of scope.
