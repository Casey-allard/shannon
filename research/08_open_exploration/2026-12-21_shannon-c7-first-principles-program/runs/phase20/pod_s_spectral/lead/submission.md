# Pod S lead submission — Phase 20 (task-130)

- Claimed task-130; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase20/pod_s_spectral/.
- Integrated w1 Handelman prospective LP/size + Q values/SLSQP; w2 sparse
  Gram size obstruction/no SDP; w3 H first-order tangent LP +2.5146 and
  no-counterexample scan; w4 symmetry orbit counts/local L; w5 audit.
- Verdict: no actual SOS/Handelman certificate, no rigorous dual gap, no
  explicit separating direction/counterexample Q<0. Q_C0* positive at
  known/sampled points (min .00222476 H/p_outer tie); H first-order local
  min; d_H ray increases. Handelman 586-orbit degree3 LP and sparse Gram
  SDP formulated but not assembled/solved (59,340 monomials /5,162,667
  invariant vars); symmetry order16464; no solver objective/gap/cert.
  C0* makes known five positive (H min,p_outer near tie); C0=C_H fails n6
  p_outer; no finite-only Θ claim; corridor unchanged.
