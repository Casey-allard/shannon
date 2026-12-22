# Pod S lead submission — Phase 36 (task-177)

- Claimed task-177; same five workers under runs/phase36/pod_s_spectral/.
- **No n21 R2≤0/Rphi≤0; no drop below n9 .006290758767.**
- Lowest n21 R2 .050201623218 at direct n12bestR2⊕n9bestR2 and
  n15bestR2⊕n6bestR2 (w1; D4719; w5 verified AB direct; C/D w1/w3 values),
  above n18 .012581517534 and n9 .006290758767.
- Lowest n21 Rphi 1.053952245671 at w2 shear key n6bestR2⊕n9bestRphi⊕line
  s[0,0,0,0,0,5],D4961,R2 .455361709827; w4 finds 1.053952245685 at
  s[0,0,0,0,0,2] same rounding; below seven-lines direct1.067434640676.
- Best sheared R2 .121268174001 (w2 keyD n6bestR2⊕n9bestR2⊕line
  s[1,5,0,0,0,0],D4563,Rphi1.157844119309,RJ.040227680418,Rfull+.067322318160)
  above direct best .050201623218.
- w1 direct sums complete/order scan sampled17 evals each R2 unchanged;
  w2 five K18 keys 926 evals s∈F7^6=117649 complete outputs/witnesses;
  w3 18+3 shear theorem any φ,effective s F7^6,7^12 shears; no all-n proof;
  w4 completed after w5 audit: 363 shears/3 K18 bases no R2 improvement,
  direct R2 .050201623218 full7×21 hitting all823542 verified, best shear
  Rphi1.053952245685; w4 not audited by w5.
- w5 re-audit pass:false,audit_complete:false,core_checks_pass:true ONLY
  because w4 outputs appeared after its audit; verified AB direct,w1/w2/w3
  numeric.
- All float64; no exact/interval cert; no all-n proof; no finite-only Θ
  claim; corridor unchanged.
