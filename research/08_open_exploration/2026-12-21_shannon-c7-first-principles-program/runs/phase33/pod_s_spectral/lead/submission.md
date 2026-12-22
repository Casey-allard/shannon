# Pod S lead submission — Phase 33 (task-168)

- Claimed task-168; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase33/pod_s_spectral/.
- **Honest final answer: YES, rigorous rational/interval G3 certificate
  completed by w2.** Certified endpoints: R_J+ΣG3≥r_lo=391394914209101/
  62500000000000000=.006262318627345616>0, so R2≥r_lo rigorously;
  c3_lo=.0006958131808161795>0, c3_hi=.0006958573464183945; c0=
  .000698973196344784<c3_lo? No: c3_lo<c0 shortfall3.16e−6; full baseline
  R2/c0 not certified. Intervals R_J[−.020822570210624846,
  −.02082256958379069], ΣG3[.027084888837970462,.027085285701556237],
  actual gaps[.027113328609244265,.02711332901311886]. Fraction outward
  rounding1e−18, exp/log rigorous remainder bounds, branch checks pass;
  outputs 01_interval_certificate.json/02_certificate_summary.json.
- w1 exact cubic field/u1 bracket width7.89e−33; exact atoms/probs; moment
  intervals widths~1e−28; outputs present.
- **barG interval NOT completed** (w3 float only: ΣbarG=.027110716433,
  RJ+Σ=.006288146333>0,c=.000698682926; residual level4 support2 2.6124e−6);
  numeric barG margin stronger than rigorous G3 r_lo but un-certified.
- **G4 numeric only does NOT reach c0:** ΣG4=.027110549883,RJ+G4=
  .006287979784,c_G4≈.000698664420<c0 by3.09e−7; rounded inputs error~3.07e−8;
  residual2.78e−6; below numeric barG. G5 numeric matches actual R2 to input
  rounding~3e−8 but not rigorous/distribution-free.
- w5 audit early pass:false predates completed outputs; no final audit of
  w2 rational certificate. No all-n/uniform proof; no R2≤0; no finite-only
  Θ claim; corridor unchanged.
