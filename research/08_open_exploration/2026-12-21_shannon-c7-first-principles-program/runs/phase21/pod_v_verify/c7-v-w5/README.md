# c7-v-w5 (Phase 21) — full586 Handelman sample Farkas verified (numerical obstruction only); no SOS/global certificate; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (4 candidates),
`scripts/{common.py,build_submission.py,audit_handelman_farkas.py}`,
`outputs/{handelman_farkas_audit.txt,prior_art_phase21.txt}`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **Actual full586 degree≤3 Handelman orbit-sum LP on 140 sampled positive P3
  points is INFEASIBLE with a robust Farkas dual.** w4 verified orbit counts
  `[1,1,20,564]`=586, raw monomials degree0..3 `[1,343,58,996,6,784,540]`,
  cumulative `C(346,3)=6,843,880`, orbit size sums equal raw. w2 built
  `A` 140×586 (rank137) and `q=L_C0*(p)` (actual range
  **[1.2514463,1.2658223]**; w2 README's `[.0022247,~.85]` is stale).
  HiGHS primal `A c=q,c≥0` status2/model8 infeasible. Farkas
  `min q·y s.t. Aᵀy≥0,|y|≤1`: **`q·y=−.001307884884198529`,
  `min Aᵀy=−8.673617379884035e−19`**, max `Aᵀy=.0059368`. Rounded `y_num/1000`:
  `q·y=−.0012239837042946622`, `min Aᵀy=+1.1843951790732696e−09` robust.
  My independent `np.load` audit (`outputs/handelman_farkas_audit.txt`)
  reproduces `q·y`, `min Aᵀy`, primal infeasibility; rhs+1e−6 still
  infeasible; rank A=rank[A q]=137. Pod V w2 `260_...` agrees.
- **Independent w1 check:** 180 positive face samples, full586 LP infeasible,
  rank137, Farkas `min_bTy=−.00283555482684505,min Aᵀy=−1.7347e−18,y_norm
  11.8259` (42.38s). **Degree2** 22 variables (1+1+1+19) on39 P3 samples
  infeasible, Farkas `q·y=−.86952695756,min Mᵀy≈−3.9e−18`, |y|≤1.
- **Meaning / limits:** any global degree≤3 orbit-sum Handelman
  representation `Q=Σ c_o(orbit sums), c_o≥0`, at `C0*=.40488175` would have to
  match these actual positive P3 samples. So (assuming accurate A/q floats)
  this is a **robust numerical obstruction to existence of such a degree≤3
  orbit-sum Handelman certificate**. It is **NOT** a counterexample `Q<0`
  (q positive on samples), **NOT** a global nonnegativity proof, not an exact
  rational/interval certificate, and does not rule out SOS/Gram, degree4+ or
  other multipliers/C0. No PSD/SOS SDP run, no PSD matrices, no global
  primal/dual SDP gap.
- **Solver/artifact caveats:** lead300-sample LP returned status4 HiGHS15
  "model_status Unknown, primal Infeasible" → solver artifact, not a
  certificate; ignore as proof. w1 **restricted 41-variable** LP
  (const+deg2+diag p_i³+ordered p_j²p_i; rank21<41) infeasible on 300+150
  random affine-hull points `pH+Bz` that are **off-simplex** (p not constrained
  ≥0); this is not a valid Handelman test on P3 and not evidence Q<0. Only the
  full586 Farkas on actual positive P3 points is meaningful.
- **Q_C0* search:** known values all positive: H .002224761133, p_outer
  .002224761133, H×H .150591718695, uniform3 .85671836349, uniform6
  .03989162, p1 .013350214758, p2 .161684483225, p1³ .607570691353,
  p1⊗p2 .463269210799. H first-order tangent LP min `∇Q·d=+2.514626657775>0`
  (Phase20/w3). w3 SLSQP: H stays H .002224761133 (success,nit5,minp0);
  uniform stationary .85671836349; random vertex1 descends .492947→
  .2708332542 (nit20,Ares2.5e−13,Rfull .276956279) still >H; random vertex2/
  mix not completed. **No Q<0/separating direction.** First-order/local only;
  no full Hessian/global/B&B proof.
- **Carried:** c_H=.027083737 stands; corrected mixture R_full=.403201620267,
  R_rep=.502365052926, per-n=.067200270>c_H; c_cap=.01915 retracted; Bellman
  finite-DAG roots ≤1 at c_H with H/H×H saturation1; four valid bounds
  positive tested; R_full valid, not ordered vs R2 in general; normalized
  Phase18 nonordering example valid; raw4.439 invalid. α(C7⁴) authority ONLY
  `108≤α≤112` (Lean114); never108 upper; α(Q_H²)=21; m4 exact state; θ(Q),
  θ-tightness,Θ(C7) open; no Pod T phase21.
- **Hygiene:** binary `.npy` outputs `handel586_A140.npy`, `handel586_q140.npy`
  (and possibly c), `slsqp_best.npy`; w4 gz member JSON22.9MB; flagged; no npy
  from me. w2 README q-range stale; w5 early audit incomplete before full586
  outputs; Pod S root absent at poll; only Pod S/V dirs (no Pod E/T). No
  pycache from me. **No complete proof; no corridor movement.**
