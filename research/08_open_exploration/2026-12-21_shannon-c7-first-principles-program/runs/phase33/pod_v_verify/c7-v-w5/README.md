# c7-v-w5 (Phase 33) — distribution-free barG collapses to G2 (short .000944); G3_adj local n9 positive .006262482; G4 numeric; no interval certificate at poll; alpha record

**No complete proof or R2/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase33.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Distribution-free barG collapses to base G2

- **Actual n9 crystal-specific barG** sum `.0271107164332215` vs actual gap
  `.0271133288668357` (residual2.6124e−6); `RJ+barG=.00628814633349>0`.
- **Worst-case distribution-free barG = G2 exactly:** any `Y∈(0,ln3)` is
  realizable by support-3 `q=(1−2t,t,t)`, `C=1−4t+6t²` spans (1/3,1).
  An adversary puts all prefixes in support class s=3 (`a3=1`) with the
  same global moments; then barG=G2 exactly. At n9 moments
  `ΣbarG_worst=ΣG2=.019878462865947`, **RJ+barG_worst=−.000944107234<0**,
  short `.000944107234`; c_env=−.0001049008. Explicit moment-matched
  two-point adversaries (m1,m2,m3 residual≤1e−16): L1 weights
  `.79296@.165619/.20704@.336584`; L2 `.10971@.017353/.89029@.570839`;
  L3 `.55499@.166521/.44501@.243341`; L5 `.15208@.048367/.84792@.361116`.
  **barG is crystal-specific positive only; not distribution-free/all-n.**
  Pod E w4 SLSQP multi-start crashed/killed; analytic summary agrees.

## 1. G3_adj — valid moment-dependent lower bound, local numeric certificate

- Formula: Gaussian two-point `p=(1−γ/√(γ²+4))/2`, d=√(v/(p(1−p))),
  a=μ−p d, b=μ+(1−p)d, `G3=μ+ln[(1−p)e^{-a}+p e^{-b}]`, valid if nodes
  in `[0,ln3]`; cubic Hermite q≤e^{-y} since f⁽⁴⁾=e^{-y}>0; v=0→G3=0.
  Nodes outside fallback to valid G2 (flagged).
- **n9:** Phase33 raw G3 levels `[0,.002319436705819,.017264762491053,
  .000726520848148,0,.006774367226902,0,0,0]`, all ≤actual gaps; raw sum
  `.027085087271923`, RJ+raw=.006262517172, c3raw=.000695835241.
  w2 uniform conservative adj (1e−8/active): sum `.027085047271923`,
  RJ+adj=.006262477172, c3=.000695830796. **w5 dual-adjusted sum
  `.0270850523742066`, RJ+adj=+.00626248227448, c3=.0006958313638**.
  Captures 99.55% of gap; residual 2.824e−5.
- **All7 crystals pass conservative adj:** H .081251211; n6 leadK
  .190225595; n6 K* .030747078; n9 .006262482; n12 K*⊕K* .061494156;
  n15 K*+n9shear .037009545 (level10 nodes outside, G2 fallback flagged);
  n15 lead+n9shear .196488072. No other nodes outside.
- **Not distribution-free/all-n:** constant Y gives G3=g=0; G3 not jointly
  convex in moments; node feasibility can fail. Local float64; **no
  interval/rational certificate at poll.** Phase32 raw G3 that exceeded
  actual gaps was corrected by Phase33 w2.

## 2. G4/G5 numeric only; no interval certificate yet

- **Pod S w4 G4:** ΣG4=.0271105498832693 vs atom-rounded Σg=.0271133595263843
  (residual2.778984e−6); RJ+G4=.006287979784>0; actual assignment gap
  .027113328867. Numeric margin ~2.78e−6; quartic dual q≤e^{-Lt} has
  **max dense-grid violation6.6e−8** (q>f somewhere), not rigorous;
  baseline only.
- **G5:** ΣG5=.0271133595288056 **greater** than assignment gap by3.07e−8
  and atom-rounded sumg by2.42e−12 due rounded atoms; **cannot claim valid
  lower bound/closure without interval enclosure**; dual violation≤5e−8.
- **Interval status:** no outputs at poll from Pod S w2_g3_interval/
  w3_barG_interval/w1_exact_field (scripts only); w5 early `pass false`.
  Exact u1 isolation only: minpoly x³−2x²−x+1 irreducible, Fraction bracket
  `[554958132087/10¹²,554958132088/10¹²]` width1e−12, P′<0 ⇒ unique root.
  No outward-rounded log/exp enclosures, no rational G3/barG/G4 bounds,
  no exact r>0/c=r/9, no all-n certificate.

## 3. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P15; R₂/Rφ positive tested incl n15;
  barG distribution-free fails; G3_adj local n9 positive; G4 numeric; no
  rigorous interval/all-n cert; actual n9 R₂=.006290758767 positive;
  H−L positive. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid min H
  +.04705074; K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926;
  c_cap retracted; Q baseline w4 vertex .159996678354<p2 .161684483225;
  p2 min sampled P2 R_J/B2.
- **Hygiene:** root E18:44:01 says w4 no docs at final but its
  adversarial_summary/README appeared18:44:06; Pod E w4 SLSQP crashed then
  later summary only; Pod S w5 early passfalse; no root S poll; no Pod T;
  binary npys prior flagged; no npy from me; no pycache. **No complete
  proof; no corridor movement.**
