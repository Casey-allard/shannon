# Pod S lead submission — Phase 24 (task-140)

- Claimed task-140; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase24/pod_s_spectral/.
- **Immediate answer:** corrected n=2 level-1 SOS SDP was actually run by w1:
  CLARABEL INFEASIBLE (145.6s), SCS INFEASIBLE (25.3s). No certificate, no
  Gram/PSD/rational reconstruction, no rigorous dual/Farkas gap. w2
  independent A,L match but SCS timed out/failed (failure JSON only). w5
  re-audit pass true,audit_complete true; numeric-only; no actual certificate.
- Corrections: uniform face valid (Phase23 lead wrong-face claim retracted);
  old w2 error only target scaling; corrected P2 values p2 .161684456,
  p1² .384305579, uniform .959181065, w4 vertex .159996678 (min sampled;
  Rfull .226431399>0); no Q<0.
- No P2 certificate; higher module degree/exact dual/counterexample open;
  lift only products P2⊗P1 not nonproduct P3/P6; no finite-only Θ claim;
  corridor unchanged.
