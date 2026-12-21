# Pod S lead submission — Phase 23 (task-137)

- Claimed task-137; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase23/pod_s_spectral/.
- Lead detected w2 SDP invalid face (B=nullspace(W2) around uniform gives
  W2p=θ²/49·1 not θ^-2·1; w2 numeric values inconsistent with true P2).
- Integrated w1 Handelman d3/d4 infeasible with Farkas/rational y; w2 no
  valid certificate (wrong face/not solved); w3 P2 search; w4 lift only
  products; w5 audit pass with baseline correction p2 not min.
- Verdict: no P2 certificate; Handelman d≤4 fails on samples; valid SOS SDP
  not solved; P2 sampled min w4 support23 vertex .159996678 below p2 .161684;
  all positive; p2 local tangent min+1.6972; lift fails nonproduct P3/P6;
  numeric only except w1 rational Farkas on stored floating A,b; no
  finite-only Θ claim; corridor unchanged.
