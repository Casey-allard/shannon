# Pod S lead submission — Phase 44 (task-201)

- Claimed task-201; same five workers under runs/phase44/pod_s_spectral/.
- **NEW n12 NON-PRODUCT RECORD BELOW SEMIGROUP 2a FOUND (w1); lead independently
  verified rank4/hitting2400 bad0.**
  K9=n9bestgap [[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]];
  s=[4,2,2],φ_i=(s_i,0,0),L=(1,2,3). K12 rows
  [[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
  [0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]].
  rank4; hitting2401 nonzero bad0; D=149 (all3^12 enumerated w1);
  **R2=.04042893361482491 < 2a=.0439108644508406 by .003481930836 (7.93%)**;
  Rphi.661998980405,RJ−.003234735524,Rfull−.065035952278,Ea3.843092805525,
  target2.263053643645,Cfull.111023022267. R2/Rphi positive,not≤0; Rphi not
  below known n12 best .573899143626; no drop below b=.006290758767.
- w1 all343 shears×5 K9 bases=1715,56.6s; only n9bestgap beats2a; others best
  R2 n9bestR2 .049675300895,n9bestRphi .278329658,orbit5 .174836668,orbit6
  .352755895. Validation K*² D121 order-min .04391086445084; only original
  6+6 partition factorizes (of462); no order/Rphi local optimization of record.
- w2 n15: all2401 shears n12best+line best R2 .122611039929>a+b .028246190993;
  direct D429 base .028246190992527 validated;106 perms bestR2 unchanged,
  bestRphi .796292650 at R2 .245204613; K6→K9 twists not attempted.
- w4 n18 twists341 baseline D1331 .065866296676>2b .012581517534,no improve;
  n21 twists5 random D8409–8725 R2 .8459–.9946>>2a+b, baseline .050201623218;
  lower_direct_n21 is ~2e−13 rounding artifact not real.
- w3: atoms H,K*,n9baseline indecomposable all coordinate bipartitions; products
  n12/n15/n18/n21 block MI0; n9 b from shear K6base+L; no general subadditivity;
  new n12 witness confirms coupling can beat semigroup.
- w5 semi-audit final **pass:true,audit_complete:true**: independently confirmed new n12 witness (rank4/hitting2400 bad0,D149,clean recompute matching w1 exactly); refutes n12 semigroup R2 target/lower-bound conjecture; old no-beat applies only old candidate sets; other candidates semi-audited from outputs. New record not order/Rphi/RJ optimized.
- Open: w5 confirmed new record (other candidates semi-audited); no sub-semigroup n15/n18/n21 found;
  new record not optimized; coverage limited; float64 only; no exact/interval
  cert; no all-n proof; no R2/Rphi≤0; no drop below b; no finite-only Θ claim;
  corridor unchanged.
