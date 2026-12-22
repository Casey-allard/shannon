# c7-v-w5 (Phase 38) — exact M=3 triple/15-grid minima at pure endpoints; no R₂/Rφ≤0/drop; continuous M≥3 optimizer absent; w5 PASS only harness audit; geometry/Carathéodory no vertex-min proof; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase38.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Only completed valid M≥3 evidence — exact M=3 triple and coarse grid

- **Triple evaluated by Pod E w5 independent harness:** K1 n9best
  `[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]`;
  K2 n9Rphimin `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`;
  K3 `[[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`,
  hitting True. `rank(K1+K2+K3)=5`, `L=H1∩H2∩H3 dim4 size2401`, qsize49,
  union cosets139, `Z0=Nθ^{-9}=2.415977352616`.
- **Endpoints:** K1 R₂=.006290758767105054, Rφ=.5164315747890094,
  R_J=−.020822570099703785; K2 R₂=.26145148765148174,
  Rφ=.42968279114912966, R_J=.20262957313770014; K3
  R₂=.38350076784794607, Rφ=.6605846147140892, R_J=.2837585684618633.
  `tot_weight=1.0000000000000007`, `Zerr 2.66e−15…3.11e−15`.
- **Pair slices reproduce Phase37:** λ(.75,.25,0) R₂ .6500188278614059,
  Rφ1.035452667143546; λ(.5,.5,0) R₂ .9399781556079725,
  Rφ1.2565195259076913; λ(.25,.75,0) R₂ .8506741456931022,
  Rφ1.1078989416406404. Uniform3: R₂=1.3333605931097576,
  Rφ=1.6363458820000858, R_J=1.1813069034551669.
- **15-point coarse simplex grid (weights multiples .25):** min R₂ at pure
  K1 `.0062907587671050536`; min Rφ at pure K2 `.42968279114912966`; min R_J
  at pure K1 `−.020822570099703785`. Interiors high/positive (e.g.
  λ(.25,.25,.5) R₂1.275155721,Rφ1.581474535; λ(.5,0,.5)
  .958303750/1.270525823; λ(0,.25,.75) .771490627/1.107607806).
  **No R₂/Rφ≤0; no drop below pure endpoint minima.**
- **Coverage limited:** one triple, 15 grid points + endpoints/pair slices;
  no continuous Dirichlet/SLSQP/projected optimizer result; float64; no
  global/all-n proof; no counterexample; no Θ.

## 1. Search/optimizer status — w5 PASS is not an optimizer certificate

- Pod E w5 report PASS covers its own M3 endpoints/pair slices/15-grid plus
  inventory/claims audit. It explicitly records **w2 output dir empty, w1 no
  new M3 mixture JSON, w4 M3 NOT completed (endpoints of 12 crystals only)**.
- Pod E w1 `mixture_multi.py` and w2 `01_m3_mix_search.py` scripts exist but
  no outputs at poll; root E/S absent at poll.
- Pod S w5 early `pass false`; Pod S w1 `validate_pairs` output present;
  Pod S w2 `familyB_singles`: C0 s(1,6) R₂ .006290758767103055,
  Rφ .5164315747914949; C4 s(0,0) R₂ .12528616388052427,
  Rφ .4837978495718205; s(1,0) R₂ .309521188916,Rφ .503656873143,
  Rfull −.077177145; **bestR₂ [1,6]=.006290758767103055, bestPhi[1,2]=
  .4770951150395357 > global .429682791, bestRJ [6,1]=−.0208225701**;
  no lower. `familyB_mix.log` empty/script running; Pod S w4
  `02_multi_search.py` pending at poll.
- **No M≥3 continuous multiweight optimizer output at poll; no claimed
  multiweight minimum accepted beyond the one-triple grid; no proof
  mixtures cannot beat vertices; no counterexample; no Θ.**

## 2. Geometry/theory — coset counts; Carathéodory does not prove vertex min

- Pod E w3 12 crystals: pair ranks `{6:58,5:8}`, intersections
  `{343:58,2401:8}`. 220 triples rS `{8:91,7:9,9:120}`; coset classes min
  **7057** (n9best,n9Rphimin,n9scan_greedy_100, rS7, dimL2, size49,
  rpairs[5,5,5]) max **351919** (n9best,greedy1,greedy2,rS9,dimL0).
  495 quadruples rS `{9:491,8:4}`; coset classes min65197, max468595.
- For subset S: `L_S=∩H_k=(ΣK_k)^⊥` dim9−rS, size7^{9−rS}; Q=G/L_S dim
  rS; H_k/L dim rS−3; intersection over T has size7^{rS−rankΣK_T}; union
  coset classes by inclusion-exclusion `Σ(−1)^{|T|+1}7^{rS−rankK_T}`. Row
  law invariant on L_S cosets; exact quotient DP.
- **No convexity/quasiconcavity/stationarity theorem:** Carathéodory gives
  ≤M weights already and does not imply a vertex minimum. Pairwise interiors
  above endpoints say only edges; a nonconvex function could have a
  multi-component interior dip. No obstruction found either; no proof; no
  counterexample.

## 3. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P21; R₂/Rφ positive tested incl n21;
  n9 best R₂ `.006290758767` and global Rφ `.429682791149` unchanged; M3
  exact grid minima pure endpoints; full optimizer incomplete. Phase33 G3
  local rigorous n9 interval `R_J+G3∈[.006262318627346,.006262716117766]>0`,
  c3≥.00069581318, not uniform. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121;
  B2 valid min H+.04705074; K2/TK only R2; B1 P2 new min .1703205175864;
  c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex .159996678354
  <p2 .161684483225; p2 min sampled P2 R_J/B2.
- **Hygiene:** root E/S absent at poll; Pod E w5 PASS not optimizer; w1/w2
  scripts only; w4 M3 not completed; Pod S w2/w4 pending; **Pod S w2 created
  `scripts/__pycache__/02_familyB_mixtures.cpython-315.pyc` (20:22:25)** —
  pycache hygiene violation by teammate, not by me; I created no pycache/npy
  in this phase. Old Phase37 w1 invalid mixture artifact not used. No Pod T;
  binary npys prior flagged. **No complete proof; no corridor movement.**
