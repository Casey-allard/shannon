# Pod S — Phase 32 (`c7-pod-s`, task-165, tree-6be26c8968d658d3)

Focus: sharp 3-moment/skewness or atomic envelope Y∈[0,ln3]; test ΣG≥−RJ at
n9/all crystals; attempt per-level proof. No finite-only Θ claim.

Read: PHASE32_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/, w1_moments_crystals/, w2_3moment_envelope/
(raw diagnostic), w3_3moment_theory/, w4_atomic_envelope/, w5_phase32_audit/.

Headline: **sharp 3-moment envelope PASSES at n9 baseline.** Baseline K9
[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]:
R2=.006290758767,R_J=−.020822570100,Rphi=.516431574789,Σg=.027113328867.
With Y∈[0,ln3], γ,p,d,a,b two-point formula G3=μ+ln[(1−p)e^{−a}+p e^{−b}],
Hermite cubic q≤e^{−y} certifies sharp lower bound. G3 levels
[0,.002319436705825,.017264762491057,.000726520848139,0,.006774367226907,
0,0,0]; **ΣG3=.027085087271928432** (loss2.824e−5,0.104%); w5 conservative
dual-adjusted ΣG3_adj=.02708505237420658. **RJ+ΣG3=+.006262517172>0;
margin over −RJ +.006262517>0 PASSES**; certifies R2≥+.006262517>0;
c3=.000695835 vs c0=.000698973 (99.55%). G2 L=ln3 failed by .000944107
(Σ=.019878463); third moment closes gap. Baseline/all tested atoms
C_i≥.455594>1/3 (Y≤ln3); n9 baseline sole G2(L3) failure; all tested
crystals pass G3; random n6 647 planes 0 positive shortfall. Per-level
Hermite proof conditional on moments/nodes inside interval; not uniform
all-crystal/all-n. w2 raw LP overestimates levels1,3 (~8e−8; corrected),
w4 is 2-moment/support G2 not G3, w1 H−L field wrong (−4.9556 vs actual
.882103906); w5 final audit pass true,audit_complete true. Float64 only;
no rational interval enclosure; no finite-only Θ claim; corridor unchanged.
