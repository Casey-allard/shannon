# Submission — c7-pod-s/c7-s-w4, solve-phase70

**Scope:** `runs/phase70/pod_s_spectral/w4_product_audit/` only. Prior dirs read-only.

## Results

- Independently verified n18new K18 via MITM split9+9: D2069,Rphi=.8201487036600312,R2=.5210083565049715,RJ=.3715502260713288,Rfull=−.3661345472349442,Ea6.3598434241945165,target3.745073971007466,Cfull.03408358381113028,Z5.83694656835274.
- **NEW n21 record=n18new⊕L3:** D6207,rank7,hitting823542 bad0,Rphi=.9726393666137092,R2=.6022595675936193,RJ=.4528014371596836,Rfull=−.284883336146291,Ea7.124091387305716,target4.195111018013183,Cfull.020035938722389516,Z7.8321922181610715. Beats current n21 .9843323603923446 by .0116929937786.
- **NEW n24 record=n18new⊕K6min:** D22759,rank8,hitting5764800 bad0,Rphi=1.1169961080013744,R2=.6929631464545203,RJ=.5174412455223338,Rfull=−.317963436156397,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486567,Z10.509473441956603. Beats current n24 1.1171677472001178 by .0001716391987.
- Additivity direct D stats vs factor sums/products; full K21/K24 in outputs/01_n21_n24_D2069.json. Landscape n24+2L3 1.125130029567331,n27 1.249831494809162,n30 n12new1.379236983949647,n30 2K6min1.413843512342747,n36 1.640297407320062—no further additive improvements; factors unchanged. No Rphi≤0; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n21_n24_D2069.py`; `outputs/01_n21_n24_D2069.json`.
