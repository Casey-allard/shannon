# Phase 63 submission — `c7-s-w1`: new additive n15/n18/n21 products from n12 record

**Scope:** Phase 63, Pod S, task-249. Write scope only this directory.
**Verdict:** Independently built/validated block-diagonal products of n12new D153 K rows with L3, n6Rphi_min, n9bestRphi: **n15 Rphi=.7115789432432664,D459,rank5,hitting16806 bad0** (prev .7217439711627707, improve .010165027919504); **n18 .8559356846309791,D1683,rank6,hitting117648 bad0** (prev .8593655822778619, improve .003429897646883); **n21 .9887710714387667,D6273,rank7,hitting823542 bad0** (prev .9989360993582488, improve .010165027919482). All R2/RJ/Rfull/Ea/target/Cfull in JSON/README. Additivity holds to ≤6.7e−13 (Rphi diff≤1.93e−14); D product exact; block-preserving order invariant≤8.9e−16. All8 hitting L lines same factor Rphi .1524906629536505; best n6/n9 factors are n6min/n9bestRphi; alternative additive combos higher. No non-product twists run; no Rphi≤0; no finite-only Θ claim.

## 1. Witnesses/metrics

Full K rows and EC in `outputs/01_products.json`; compact rows in README. Products direct Cartesian D stats match factor sums:
n15 D459,Rphi.7115789432432664,R2.4153175780676177,RJ.3330457785412730,Rfull−.0631534692015503,Ea4.793284846562089,target2.8225862049045243,Cfull.06332768170534316.
n18 D1683,Rphi.8559356846309791,R2.5060211569285320,RJ.3976855869026297,Rfull−.0962335692116567,Ea5.799428441056768,target3.4150665437290835,Cfull.03619504765869751.
n21 D6273,Rphi.9887710714387667,R2.5955178546304545,RJ.4544241405896292,Rfull−.1915491228107609,Ea6.930324741704595,target4.081009086174807,Cfull.0204563902557056.

## 2. Files

`scripts/01_products.py`; outputs `01_products.json`,`summary.json`; README/submission. No files outside scope; no __pycache__; no finite-only `Theta(C7)` claim.
