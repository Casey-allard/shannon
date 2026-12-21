# Pod S — Phase 20 (`c7-pod-s`, task-130, tree-6be26c8968d658d3)

Focus: actual symmetry-reduced SOS/Handelman certificate for Q_C0*≥0 on P3
(p=pH+Bz,p≥0); sparse truncated Gram/constraints, exact rational
reconstruction or rigorous dual gap; if no cert, explicit separating
direction/counterexample. No finite-only Θ claim.

Read: PHASE20_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/, w1_sos_handelman/, w2_sparse_gram/,
w3_counterexample/, w4_symmetry_theory/, w5_phase20_audit/.

Headline: NO actual SOS/Handelman certificate, NO rigorous dual gap, and NO
explicit separating direction/counterexample Q_C0*<0 found. Normalized
Q_C0* min +.002224761133 at H/p_outer tie; known/random/mixture/coset/p_t
samples positive; H first-order optimal over P3 tangent cone with min
gradient·d=+2.5146266578>0 (HiGHS optimal); d_H ray increases. Formulations:
586-orbit degree3 Handelman LP prospective not assembled/solved; sparse Gram
size obstruction 59,340 degree2 monomials / 5,162,667 invariant quadratic
vars before hyperoctahedral blocks; symmetry group order16464, ambient
orbits d0..6 count; no SDP/LP run, no objective/gap/PSD/rational cert.
w5 audit pass true empty discrepancies with SOS/p_t gaps flagged. C0* fixes
known benchmarks (H min, p_outer near active); C0=C_H fails n6 p_outer.
Corridor unchanged.
