# c7-v-w5 (Phase 23) — exact p2 Q(u1) values; p2 min sampled R_J/B2; Q baseline vertex correction; no P2 certificate; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/prior_art_phase23.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **Exact p2 in Q(u1) verified (w1):** `u³−2u²−u+1=0`, θ=7/(1+2u), support21,
  exact weights in `exact_p2_weights.json`; exact field arithmetic verifies
  `W^{⊗2}p=θ^{-2}1` all49 states, weights≥0,sum1,m=θ^{-2}. Exact
  `EC0=(−77739/49)+(174760/49)u+(−62372/49)u²=.7397222877822244`;
  `EC1=(2799/7)+(−6276/7)u+320u²=.8506666526062364`; target .22851885825988036;
  **R_J=.23469653145681188, B2=.22611466941223177, R2=.311468746**;
  B1=.1810922014; z=[.2602777122,.1493333474],Var=[.04214363,.03692401],
  Cov−.0117576,E[a].3880682115,m.0908519723. Known p1² R_J.4099998068/B2
  .3890568830; uniform n2 R_J1.4071988216/B2=1.0602493856; p1 .2049999034/
  .194528442; S20 s.6 .1933887094/.1897704214. w5 PTC PASS5/5.
- **p2 remains min sampled R_J/B2; no below-p2 or negative.** w1 1200 unique
  random-objective LP vertices, supports21:2,22:2,23:52,24:167,25:977; p2
  orbit min RJ .234696531456815/B2 .226114669412235 equals exact p2 to
  3e−15 (**numerical value is +3e−15 ABOVE exact p2; w1's `below_p2_RJ` row
  is a tolerance/mislabel, not a real below**); next distinct vertex support24
  RJ .271052725/B2 .252138412. w4 150 verts p2 LPvertex108 min;100 mixes min
  RJ .55902738/B2 .50471093; rays min RJ .24425550/B2 .23492789>p2. w3 100
  verts minRJ .278395976/B2 .253438450;199 random/targeted segments
  concave-like midpoint>avg199/199 (no proof). w2 340 points any≤0 False,
  below_p2 False, min both p2;150 verts minRJ .27683538/B2 .25710358;120
  mixes>p2;70 deformed p2 directions all positive slopes RJ1.10379–1.55735,
  B2 1.02054–1.43369; SLSQP/Powell p2 within tolerance slightly above
  (RJ.2346965494,B2.2261146720); no below.
- **B1 positive on P2 samples (new observation):** w4 min vertex LPvertex83
  .17877708,min mix .35418079,p2 .18109220,p1².30480444,uniform.65447267,
  S20.163242. If B1≥0 on P2 then B2>0,RJ>0; **unproved**, and B1 fails H n3
  −.037884/H×H−.075768, so it cannot be an all-n/H argument.
- **Q_C0* baseline corrected:** **w4 support23 P2 vertex** (deterministic RNG
  seed20261221,p_min0,sum1,W²p residual1.25e−16) has Cfull .570917272561,
  target .334079562499, Rfull .226431399003>0, **Q=.159996678354 at C0w4
  (.404881748688)/.159996699828 at C0w3**, **below p2 Q=.161684456312/
  .161684483225**. Saved `w4_min_vertex_p.npy`. Its R_J=.282407661995,
  B2=.257748343816 — **both above p2 R_J/B2**. So p2 is NOT min sampled Q;
  w3 300 vertices Qmin .18145 missed it; w5 re-audit makes this correction.
  p2 still min sampled R_J/B2. No Q<0. p2 SLSQP stays; p2 Hessian on
  unrestricted kerA dim24 all negative (−59.906..−5.940), but p2 boundary
  support21; feasible tangent-cone LP min `∇Q·d=+1.697155891>0`: only
  first-order local min; negative unrestricted curvature not feasible descent.
- **No exact/SOS/Handelman/interval certificate on P2.** w1 Handelman d3:
  orbit [1,1,10,73],85 cols,300 samples rank12, HiGHS infeasible, reported
  Farkas minbTy−.1651191083,minATy−3.64e−17,‖y‖₂17.1534; d4 adds808 orbits,
  893 cols rank81, infeasible, reported Farkas −.001371775247,minATy
  −1.084e−18,‖y‖₂15.9201,max_t−.0128444. **Only `farkas_y` saved; A/q
  matrices absent**, signs not independently verifiable; floating numeric
  only. w2 SOS SDP: 50 Gram blocks25×25,nvar16250,2925 equality rows; only
  `Lcoeff.npy`(2925 finite),`A_sos.npz`(2925×16250 csr nnz391950); **no
  result JSON/Gram matrices/solver status → pending/unverified, no SOS
  certificate**. w4 geometry only; no lift code. No concavity proof; vertex
  enumeration incomplete; no SOS/Lasserre/interval B&B; no exact global proof.
- **Carried:** B2 valid min H+.04705074; K2/TK only R2 not RJ; four entropy
  bounds positive tested; c_H=.027083737 stands; corrected mixture Rfull
  .403201620267,Rrep .502365052926; c_cap .01915 retracted; Bellman roots≤1
  at c_H; Rfull valid/not ordered R2. α(C7⁴) ONLY `108≤α≤112` (Lean114);
  never108 upper; α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7) open;
  no Pod T phase23.
- **Hygiene:** root E18:30:44 present; root S absent at poll; w5 re-audit
  corrects Q baseline; w1 below_p2 tolerance; missing Handelman matrices/SDP
  pending; binary `.npy/.npz` outputs (`Lcoeff.npy,A_sos.npz,p2_lp_minQ.npy,
  p2_slsqp_best.npy,p2_best_vertex.npy,best_p.npy,w4_min_vertex_p.npy,
  n2_d4_data.npz`) flagged; no pycache from me. **No complete proof; no
  corridor movement.**
