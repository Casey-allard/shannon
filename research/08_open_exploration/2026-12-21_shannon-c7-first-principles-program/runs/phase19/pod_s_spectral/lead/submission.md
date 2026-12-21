# Pod S lead submission — Phase 19 (task-127)

- Claimed task-127; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase19/pod_s_spectral/.
- Integrated w1 Q3 cubic optimization/random vertices; w2 candidate scan/SOS
  size obstruction; w3 C0 intervals/maximin/finite scans; w4 correction of
  tangent normalization, C0 intervals/maximin, n6 tensor structure; w5 audit.
- Verdict: correct tangent cubic Q_C0 normalized 1−lnC0−C_full/C0−target ≤
  R_full. Known five-benchmark maximin C0*≈.404882 gives min LB +.00222476
  (H/p_outer tie); C0=1 fails H, C0=C_H fails n6 p_outer/uniform known but
  C0* fixes known; P3 random vertices/mixtures positive at C_H; no Q<0 at
  tested C0 on P3 and no R_full≤0 counterexample. No SOS/moment SDP run, no
  rigorous B&B/dual global bound; known-only finite cert margin. No global
  proof/finite-only Θ claim; corridor unchanged.
