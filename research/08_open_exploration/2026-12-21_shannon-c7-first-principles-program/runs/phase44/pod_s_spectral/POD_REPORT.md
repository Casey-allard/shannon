# Pod S — POD_REPORT (Phase 44)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-201` |
| Phase | 44 — non-product search vs semigroup prediction; tensor factorization/MI |
| Write scope | `runs/phase44/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ claim |
| Status | Phase-44 complete; NEW n12 record below2a; w5 semi-audit final pass:true,audit_complete:true confirms witness independently |

## Headline verdict
**NEW n12 NON-PRODUCT RECORD BELOW SEMIGROUP 2a FOUND (w1).** K9=`n9bestgap` rows `[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]]`; s=[4,2,2], φ_i=(s_i,0,0), L=(1,2,3). Full K12 rows `[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]`. **rank4; hitting all2401 nonzero bad0 (w1+lead independently); D=149 (w1 enumerated all3^12 offsets); R2=+0.04042893361482491 < 2a=0.0439108644508406 by .003481930836 (7.93% below 2a).** Rphi=.6619989804046229,RJ=−.0032347355237143,Rfull=−.0650359522784276,Ea=3.84309280552469,target=2.26305364364523,Cfull=.111023022266802,Z=3.24183180346492. R2/Rphi positive; R_J/R_full negative allowed relaxations; **not R2≤0/Rphi≤0**. Rphi not below known n12 best .573899143626. No drop below b=.006290758767. w1 all343 shears×5 K9 bases=1715,56.6s; only n9bestgap beats2a; other bases best R2 n9bestR2 .049675300895,n9bestRphi .278329658,orbit5 .174836668,orbit6 .352755895.

## Other results
- **w1 validation/factorization stub:** K*⊕K* D121 order [6,9,7,0,8,3,4,5,2,11,10,1] R2 .0439108644508406 (2a),Rphi.654844100390; block-order .061494215949902. Among all462 six+six coordinate partitions, only original {0..5}|{6..11} gives K=K_A⊕K_B; factorizes P6⊗P6 original blocks; eval order doesn't change labeled factorization. No local order/Rphi/RJ optimization of new record due wrap.
- **w3 tensor factorization/MI:** R2,Rphi,RJ,Rfull additive under tensor products,D product,support product,MI0. Atoms H(n3),K*(n6),n9baseline indecomposable over ALL coordinate bipartitions: MI ln7(H1|2,dA1,dB2),2ln7(K*3|3,dA=dB3),2ln7(n9 6|3,dA6,dB2),ln7(n9 1|8,dA1,dB6). Products n12 K*²,n15,n18,n21 block MI0 with dA,dB,D values (4,4,121;4,6,429;6,6,1521;8,6,4719). n12 K*² canonical R2 .061494216 vs block-order2a .043910864451. **n9 b from shear K6base+L:** K6base .044034953+H .081251211 split .125286164 vs component minima product a+h=.103206643 vs sheared K9 b=.006290759; shear entangles first6/last3 MI=2ln7. No general subadditivity/lower bound for R2 under coupling; new n12 witness confirms coupling can beat semigroup. No all-n proof.
- **w2 n15:** direct K6best⊕K9best D429,R2 .028246190992527342=a+b,Rphi.8438536249769721,RJ−.032391485443,Rfull.0513468959473; all2401 shears n12best+line (s∈F7⁴) best R2 .12261103992859734 s[2,5,0,0],D429,Rphi.844578598402,Rfull.038621795066, far above a+b; best Rphi .8062623936032183 s[6,4,0,5],D513,R2.213208662111. Direct order105 swaps+base106 evals: best R2 unchanged; best Rphi .7962926500708414 perm[0,1,11,3,4,5,6,7,8,9,10,2,12,13,14] with R2 .245204613428. Witnesses full5×15 rank5/hitting16806 verified w2. Block-triangular K6→K9 twists not attempted. Docs present.
- **w4 n18:** K12best→K6best twists341 evals, baseline φ0 D1331,R2 .065866296676,Rphi.982266150585,RJ−.006214151431,Rfull.144513333236; no improvement/lower/negative; known n18 best n9best² .012581517534,D1521 unchanged. **w4 n21:** K12best→K9best twists5 evals (base+4 random dense D8409–8725): random twists R2 .845899798–.994600950,Rphi1.372618138–1.509461852 far worse; baseline .050201623218 unchanged. JSON lower_direct_n21:true is ~2e−13 rounding artifact; not real. Docs present.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true**: independently confirmed new n12 witness (rank4,hitting2400 bad0,D149,stats match exactly); other candidates semi-audited from outputs; refutes n12 semigroup R2 target conjecture; old no-beat only old candidate sets. w1/w2/w3/w4 docs present. Open: w5 audit of new record pending; new record not order/Rphi/RJ optimized; no sub-semigroup n15/n18/n21 found (shear/twist samples only); block-triangular K6→K9 n15 not attempted; general non-product spaces not exhausted; float64 only; no exact/interval cert; no all-n proof; no R2/Rphi≤0; no drop below b=.006290758767; no finite-only Θ claim; corridor unchanged.

Files: PHASE44_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n12_nonsemigroup/,
w2_n15_nonsemigroup/, w3_factorization/, w4_n18_n21_nonsemigroup/,
w5_phase44_audit/.
