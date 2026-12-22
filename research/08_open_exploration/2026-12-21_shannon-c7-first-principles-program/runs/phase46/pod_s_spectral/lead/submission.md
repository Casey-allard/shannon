# Pod S lead submission — Phase 46 (task-207)

- Claimed task-207; same five workers under runs/phase46/pod_s_spectral/.
- **NUMERICAL R2<0 COUNTEREXAMPLE at n12 independently confirmed (w2,w1,lead,w5).**
  K12 rows [[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],
  [0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]] = Phase45 D171
  record swap columns6↔11. rank4; hitting all2400 bad0; D171,Z3.241831803464918,
  Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863438; EC=
  [.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,
  .814984285,.814480015,1,1,1,1]; Elog2.339236165694; **R2=−.09165432488814851**
  (direct3^12 −.0916543248881605; lead/w1/w5 reproduce); Rphi=.63118416676578>0;
  RJ−.15422032613440972; Rfull−.20070418698672654. H−L12=1.17613854148181>0.
  R2≤0 relaxation refuted numerically at n12; Rphi remains positive. Float64
  only; no exact rational/interval certificate; finite-n numeric counterexample
  does not alter corridor; no finite-only Θ claim.
- w1 independently confirmed negative witness and exhaustive288 edits/82 valid:
  edit[3,7]=5 → R2−.01231490227476506,D149,Rphi.658238108061,RJ−.053207557049,
  Rfull−.096185111771; w4 confirms −.012314902274765505.
- w4 random3000 perms+2500 swap hillclimb: best R2−.025739337031672527 at
  perm[0,1,3,4,9,11,6,7,8,5,10,2],Rphi.6134937233564277,RJ−.09247457572033069,
  D171; dense D12 revalidated. Best Rphi perm .592597002804 still above known
  n12 best .573899143626; all343 plain K9 shears best R2 .019390791170.
- w2 direct3^12 enumeration+swap search132 evals found primary negative at
  swap6↔11; best Rphi swap .5957880380859777 at R2 .08227631644,D171;288 edits
  no R2 beat.
- w3 structure D171/pure shear EC/Elog/Ephi/hist/single/double JSON; docs present; w3 independently confirmed secondary negative double-edit R2−.0123149022747651 via own direct3^12+p36.stats. w1 docs present; w1 local hillclimb R2−.0190055 after2 edits; best order Rphi .587187059249 >.573899.
- w5 semi-audit final **pass:true,audit_complete:true**: independently rebuilt
  D171/rank4/hitting2400 and recomputed R2−.09165432488815961,Rphi.6311841667604474,
  RJ−.15422032613443948,Rfull−.20070418698672654; Rphi positive,H−L12 positive;
  other candidates semi-audited from outputs.
- Open: needs exact/high-precision/rational confirmation; Rphi positive/no Rphi≤0;
  best Rphi .592597>.573899 target not reached; other K9 mutations×all343 not
  fully scanned; float64 only; no all-n proof; no finite-only Θ; corridor unchanged.
