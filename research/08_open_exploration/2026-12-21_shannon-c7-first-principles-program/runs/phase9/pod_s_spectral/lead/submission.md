# Pod S lead submission — Phase 9 (task-93)

- Claimed task-93; same five workers c7-s-w1..w5 under
  runs/phase9/pod_s_spectral/.
- Lead n=3 sparse-objective LP probes: 60 trials support125, minH4.452426,
  maxcollision.014151<1/49; no counterexample.
- Integrated w2 sparse/structured counterexample search (none; n4 target
  corrected to 7^{-8/3}), w3 n2 global relaxations (level1 moment SDP
  .090852, autocorrelation LP .09085197, majorization .0907953 all too weak;
  Qhull incomplete), w5 audit pass, w1/w4 null-result theory/SOS reports.
- Verdict: collision bound ||p||²≤7^{-2n/3} remains OPEN; no certified
  counterexample n≤4; n=3 hyperplane equality 1/49/H=2ln7; s>u1 not
  attempted; corridor unchanged; no finite-only Θ claim.
