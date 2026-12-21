# c7-v-w5 (Phase 22) — B2 moment bound positive; K2 variance only R2; wider search no negative; Q structured positive; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/prior_art_phase22.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **Moment route — B2 valid, variance correction critical.** `z_i=1−E C_i`;
  `−ln(EC)=−ln(1−z)≥z+z²/2`, so
  `B1=Σz−target≤B2=Σ(z+z²/2)−target≤R_J`. **B1 fails** at H u1 `−.03788423`
  and H×H `−.0757679`; **B2 positive all tested, min H n3 +.0470507426**
  (z=.41215282; z²/2=.084935), H×H .094101, Hdef .113497, p1 .194528,
  p2 .226115, p1².389057, p1³.583585, p1⊗p2 .420643, S62 .204982,S65
  .225526,p*.249405,S20 .189770, uniform n1/n2/n3 .530125/1.060249/1.590374,
  p1⁴.778114,p2².452229,S20².379541,p1⁶1.167171; R_J min H .0812512111.
  No negative B2/R_J/K2 found.
- **K2/TK variance is valid for R2 only, NOT R_J:** `K2=B2+½ΣVar(C_i)=
  ΣE[(1−C)+(1−C)²/2]−target≤R2`, but K2 can exceed R_J: p2 `.26564849>
  .23469653`, S62 `.25064383>.21074461`, p* `.30160893>.25273391`; Pod V w4
  audit K2>R_J in9/15 rows. **At H Var=0, K2=B2**: the H quadratic gain is
  z²/2, **not variance**, so variance cannot rescue the worst point. Raw
  higher moment truncations are R2-only too.
- **No uniform proof:** pointwise `z+z²/2≥p ln(1/s)+c` fails for p>p*≈.75187
  and at deterministic adjacent p=1 (z=0, energy share positive; H levels1,2
  each −.150012). KKT/support/energy give no relation to E C_i; z-only
  expansion uses means; variance not in R_J. Missing global compensation/
  potential inequality; prefix sums positive empirical only. No counterexample.
- **Wider R_J search — no negative/below-H:** Pod E w2 449 points min H
  .0812512111, any_RJ≤0 False, below_H False; n2 s=.6 grid min .19217031
  (above H, not below-H); n2 17 multistarts best p2 .234696531; n3 1200
  mixtures/200 directions min H; products positive. Finite non-exhaustive;
  H sampled min; no global proof.
- **Structured/multistart Q_C0* — no Q<0, H/p_outer tied min.** Known min
  H/p_outer `.002224761133`; H×H .15059172; uniform3 .85671836; p1 .01335021;
  p2 .16168448; p1³ .60757069. Pod S w1 134 LP vertices min H
  `.00222473747`, max .55690583; 100 mixtures min H; 60 H rays min .002429727
  at t1e−4; SLSQP20: uniform .85671841, H_eps `.0022247374` within1e−13 of H;
  **`min_L=−7.09e31` from infeasible/diverged run ignored**, negative_found
  False; best feasible H_eps.001 .00222473744 with p_min−1.1e−13 tolerance.
  w3 scan 8 hyperplanes/56 cosets minQ .002224761; n6 products .15059172;
  40 random LP support125 minQ .40565263; 5 reweighted min .38059512; 200
  low-point mixtures min .05629744>H. w2 hyperplane classification: 19608
  projective lines,29 signed-perm orbits,**8 allowed patterns all positive**:
  p_outer (0,2,2,2) `.002224811` ties H, next (0,1,2,3) .017458537,
  (0,1,3,2) .037324736,(1,1,2,2).043340982,(0,1,1,4).087658387,
  (1,1,1,3).118173304,(2,1,1,2).174523201,(3,1,1,1) product .455370065; all
  Cfull>0,Rfull>2.1,Z12.60356134. K-second mixtures positive (t.1 L .17416632,
  Rfull .25605286,RJ .39961421; t.5 L .13152842,Rfull1.13613333). **H×H↔
  p_outer interior not computed**; endpoints positive. H first-order tangent
  min+2.5146266578 only; no full Hessian/global B&B/SOS proof.
- **Phase21 Farkas qualification carried:** Phase21 synthesis error bounds
  ε_q≈1.13e−5, ε_A≈1.09e−11, ||y||1≈108 are comparable to strict margins;
  signs not rigorously preserved. The full586 sample Farkas is a numerical
  obstruction only, not an exact certificate/rational/PSD/SOS/global gap.
- **Carried:** c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926, per-n .06720027>c_H; c_cap .01915 retracted; H/H×H
  Bellman roots saturate1; four valid bounds positive; Rfull valid/not
  ordered vs R2; normalized Phase18 nonordering example valid; raw4.439
  invalid. α(C7⁴) authority ONLY `108≤α≤112` (Lean114); never108 upper;
  α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7) open; no Pod T.
- **Hygiene:** binary `.npy` outputs (Pod S w1 `best_p.npy`, prior w3
  `slsqp_best.npy`, Phase21 Handelman npys) flagged; divergent SLSQP −7e31
  excluded; w2 n2 grid .19217031>H not below-H; K2 correction; roots absent at
  poll; Pod E/S/V dirs; no pycache from me. **No complete proof; no corridor
  movement.**
