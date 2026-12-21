# Pod S lead submission — Phase 25 (task-143)

- Claimed task-143; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase25/pod_s_spectral/.
- **Verdict:** no P2 certificate. w2 level2-truncated SOS (50 blocks25×25,
  16250 Gram+1176 c=17426 vars,2925 constraints) SCS timed out~120s killed;
  no status/Gram/dual. w1 d5 Handelman orbits generated7639/raw2.87M but LP
  assembly/solver did not return result before finalization; no matrix/status/
  dual. No exact/interval/rational cert or Farkas.
- New alternative evidence w3: tangent Hessian of corrected cubic strictly
  negative at104 sampled true-P2 points (4 known+100 random; 0/100 positive);
  Hessian affine in p; if NSD at all vertices L concave and global min at a
  vertex—evidence only, no all-vertex cert/exhaustive vertices.
- w4 G2 orbits d0..6 [1,1,10,73,808,7639,67224], cumulative d6=75,756; u1
  minpoly cubic discr49; reconstruction design; w5 re-audit pass true
  audit_complete true; no cert/Q<0.
- Baseline all positive min w4 support23 vertex .159996678 (<p2 .161684456);
  no finite-only Θ claim; lift only products P2⊗P1 not nonproduct P3/P6;
  corridor unchanged.
