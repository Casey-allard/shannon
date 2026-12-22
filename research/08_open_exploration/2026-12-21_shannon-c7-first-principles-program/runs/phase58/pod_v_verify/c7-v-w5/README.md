# c7-v-w5 (Phase 58) — C1 vertex `.42968279114913` unchanged; **all342 pure rays have positive slope + negative curvature robustly**, explained by a real boundary `t log(1/t)` singular term (C_log>0 all342; D2→−∞), but finite-difference magnitudes diverge∝1/h and are not converged; vertex remains a strict boundary local minimum. **No interior dip/lower Rφ**: ray profiles > baseline; SLSQP/random/tangent/Hessian-vector searches best vertex; interior negative curvature noisy/conditional; no Rφ≤0/no new min/counterexample/proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md` (7 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase58.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Exact C1 vertex baseline

- q=δ0 n9 C1: Pod E w5 independent R2=.26145148765148174,
  **Rφ=.4296827911491303**, Ea2.901287858253707, Z0=2.4159773526158603,
  row sum err<1e−10; Pod E w1 `.42968279114913077/.26145148765148196`;
  w2 `.42968279114914676/.26145148765149107`; Pod S w4
  `.429682791149131/.26145148765148174`. D41; all agree. No lower Rφ.

## 1. All342 pure rays — real singular negative curvature, positive slope

- Pod E w2 h1e−3: n342, **n_negative_D2=342**, min D2 −1462.17232353662
  at g7, slope9.418108393748; min slope6.44976165341 g182. w4 h1e−3 all342
  negative min−1459.136526 g7; h5e−4−2846.965; h2e−3−749.160. w1 h.005
  D2 min−310.0471775 g252,max−100.5176,all342 negative; h.0025 min
  −604.252039 g7; D1 .0025 range5.389622–7.782998 positive. Pod S w2 all
  negative curv−351.3960759111(c238/154,slope7.9346) to−137.824513236,
  slopes5.342–7.999. Pod S w4 342 tested negative curv−103.757491972
  (c257/142,slope6.2025) to−55.47353331,median−92.84636,min slope5.078048.
  Pod E w5 h.001 342/342 negative min−1460.908696 g7,slope8.39146.
- **Nonanalytic singularity:** Pod S w1 fits
  R(t)=R0+A t+C t log(1/t)+0.5 B t²; **all342 C_log>0**, range
  .6428220481884(c11)–1.0000263136052(c259), max residual6.05e−4. Slope→+∞,
  D2≈−C/t→−∞ as t→0+. Explains finite-difference D2 divergence∝1/h:
  w2 h1e−4 g7−13900.197 vs h1e−3−1462; w4 −2687(h5e−4)/−1351(h1e−3)/
  −679(h2e−3). **Negative curvature is real singular signal, not mere
  noise; finite-difference D2 magnitudes are NOT converged; do not quote a
  single exact D2.** Vertex is strict boundary local min along rays
  (positive diverging slope), not a descent direction/local max.

## 2. No interior dip/lower Rφ

- w1 ray_profile g1 t .01 `.487569`,.05 `.639684`,.1 `.790383`,.2
  `1.018622`,.25 `1.105331`,.4 `1.301875`,.5 `1.374201`,.6 `1.396795`,.75
  `1.346391`,1 `.868538`; min positive-t `.487569`>baseline; all profile
  Rφ>baseline True. w2 g7 t.001 `.438369813`,.005 `.464486394`,.01
  `.491548678`,.02 `.537628154`,.05 `.663900301`,.1 `.819933739`,.2
  `1.047228430`,.5 `1.350231783`,1.0 `.429682791149` (other vertex).
- Pod S w2 min ray `.44075456531755`>vertex; min mid-ray `1.14522510529`
  c112; **11 supports SLSQP+random2401 evals19.2s best vertex
  `.42968279113892316`, delta0**, no negative trajectory. Pod E w2 best
  dip identity `.42968279114914676`, below flags False; w5 no rays below
  baseline, min ray `.42968279114913`, max `.43439717448`, slopes5.881–8.731.
- Pod S w4 150 tangent directions all negative vHv−240.298..−316.101, min
  −316.101174913 at support[116,59,37] weights[.013559572,2.449e−7,
  .986440183], linear7.795571998, quad−158.0506; **line search best
  `.438469007856`>vertex**, one outside; best_overall vertex
  `.429682791149131`, below_base False, Rφ≤0 False. Pod E w4 best vertex;
  random negative curvature base.92899 best line.92064>vertex.

## 3. Interior Hessian — conditional/noisy, no descent

- Pod E w2 interior n_mixtures32,n_directions64,n_negative32, min D2
  −258.55748847143 at rand5_3 support5 base Rφ1.80681083889,h6.47e−5;
  **max D2 +4525888.295** at tiny h7.53e−5—numerical noise artifact.
- Pod E w4 sparse_hessian4 g1 eps.2 base.9917077066,D2−10.2673407;
  random_dirs10 negative e.g. base.928993664,d2−47.48174367,best_line
  `.920642557` t_best−.01>vertex. Its coarse phi grid10001 baseline
  `.429687033907` high by4.24e−6 vs exact—quantitative caution.
- Magnitudes/signs sensitive h/method (Pod E w2 −258 random5 vs Pod S w4
  −316 sparse3); finite differences/tgrid not exact Hessian; no negative
  curvature descent below vertex; no interior dip/lower Rφ; no global
  Hessian/positivity proof.

## 4. Theory, carried/hygiene

- **Row law:** K_x(x+d)=q_{s+Kd}W_d/Z0; p_x=q_s/|H| linear; E[a], target
  quadratic; conditional C_i ratio quadratic/linear; Rφ(q) nonconvex,
  nonanalytic near C→1; boundary t log t explains singular D2. Vertex KKT
  first derivative>0 all342, D2→−∞ but strict boundary local min. No
  global proof/counterexample/no Rφ≤0/no new lower/no Θ.
- **Records/carried:** C1 n9 `.429682791149` unchanged; n21
  `.998936099358`, n18 `.859365582298`, n15 `.721743971163`, n12
  `.569253308209`, n6 `.296847404346`, n3H `.152490662954`; all positive.
  R₂ positivity refuted Phase46/47 (most-negative −.098152577055 D149);
  Rφ sole live relaxation all-n unproved. α(C7⁴) authority only
  `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21;
  θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap
  retracted; Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂.
- **Hygiene:** roots absent at poll; no pycache phase58 at poll; no npy
  from me; no Pod T. w4 coarse baseline high4.24e−6 flagged; D2 magnitudes
  nonconverged/divergent flagged; interior huge positive +4.5e6 noise
  flagged; Pod S w1 tlog fit and w1/w2/w5 exact baseline credible; no
  full rigorous Hessian/global proof. **No complete proof; no corridor
  movement.**
