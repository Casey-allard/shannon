# Pod S — Phase 9 (`c7-pod-s`, task-93, tree-6be26c8968d658d3)

Focus: prove ||p||²≤7^{-2n/3} for all p∈P_n=ker R_n∩Δ at u1 (or certified
nonlinear counterexample); exact vertex characterization/Fourier positivity/
entropy minimization; extend s>u1 if possible. No finite-only C7 claim.

Read: PHASE9_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/ -> w1_collision_theory/, w2_counterexample_search/,
w3_n2_global/, w4_sos_polynomial/, w5_phase9_audit/.

Headline: collision bound and entropy floor remain OPEN; no counterexample
n≤4. n=3 hyperplane exact equality ||p_H||²=1/49=7^{-2}, H=2ln7; n=2 samples
max ||p||²=.063173<.074680, minH2.846534>2.594547; n=3 random H≥4.43,
collision≤.01415; n=4 structured products pass. Stronger n=2 relaxations
(level1 moment SDP .090852, PD autocorrelation LP .09085197, majorization
.0907953) still too weak; Qhull enumeration incomplete. s>u1 not attempted.
w5 audit pass. Corridor unchanged.

w4 also proved n=1 collision bound analytically (||p||²≤(1+2u1²)/7=.230851008<.273275883) and showed naive degree-2 PSD-multiplier SOS impossible (kernel of A dim7^n−5^n gives negative quadratic; SCS infeasible n=1,2).
