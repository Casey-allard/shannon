# Pod E — Phase 63 brief (goal round 62): Tensor newest n12 D153 record with n3 line, n6 Rphi-min, n9 C1; verify rank/hitting/D and Rphi values; update additive records n15/n18/n21 (and n24 product)

**Phase 63 · task-248 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase63/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Objects

**Newest n12 D153 record** (Phase61 synthesis/Pod S w1, verified Phase62 w3/w5): RREF order0..11 rows
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
rank4, hitting bad0/2400, D153, Z3.241831803464918; Rphi `.5590882802896195` (.5590882802896–.559088280289622), R2 `.3340663669789712`, RJ `.25179456745263584`, Rfull `−.14440468029020392`, Ea4.029036883450888,target2.3725491578988067. Positive above n9 .429682791149.

**Other factors** (locate/verify rows from prior outputs, e.g. phase51/52/53/58 scripts/results or PHASE51_SYNTHESIS):
- n3 hitting line L=(1,2,3), rank1,D3; Rphi .152490662954, R2 .081251211089, RJ .081251211089, Rfull .081251211089? (verify; prior n15 product Rfull .033949361749 = n12 Rfull + line Rfull; n3 line Rfull .081251211089).
- n6 Rphi-min (n6 Rphimin) rank3,D11,Rphi .296847404346 (prior n18 D141×K6min product .866100712550= .569253308209+.296847404341; verify exact rows from Phase51/52 outputs).
- n9 C1 K rows `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`, rank3,D41,Rphi .429682791149,R2 .261451487651,RJ .202629573137674,Rfull−.047144442520557.
Tensor product construction: concatenate coordinates / direct sum codes K_A⊕K_B = {(a,b):a∈K_A,b∈K_B}⇒rank sum,D=D_A D_B (verify D multiplicative), hitting product (if both hitting then product hitting; verify brute). R2/Rphi/RJ/Rfull additive under contiguous product/order (verify).

## Expected additive values to compute/verify exactly

- **n15 = n12 D153 ⊗ n3 line:** rank5,D=153*3=459; predicted Rphi `.559088280290+.152490662954=.711578943244`; R2 `.334066366979+.081251211089=.415317578068`; beats prior n15 record `.721743971163` (D141×line) by `.010165027919`.
- **n18 = n12 D153 ⊗ n6 Rphi-min:** rank7,D=153*11=1683; predicted Rphi `.559088280290+.296847404346=.855935684636`; R2 `.334066366979+R2(K6min)`; beats prior n18 record `.859365582298` (n9C1²) by ~.0034299! Verify exact K6min values/hitting/D.
- **n21 = n12 D153 ⊗ n9 C1:** rank7,D=153*41=6273; predicted Rphi `.559088280290+.429682791149=.988771071439`; R2 `.334066366979+.261451487651=.595517854630`; beats prior absolute n21 record `.998936099358` (D141×C1) by ~.010165027919 and old shear best1.011856. Verify.
- **n24 product:** compute additive candidates explicitly with rank/D/hitting/Rphi/R2/RJ/Rfull: e.g. (n12 D153)⊗(n12 D153): rank8,D=153²=23409,Rphi≈1.118176560579; (n12×n3 line)⊗(n12×n3 line)=n30 not n24; alternatives n24=(n12×n3 line)⊗n9C1 (rank8,D459*41=18819,Rphi .711578943244+.429682791149=1.141261734393); n24=n12×(n6min)²? rank10,D153*121=18513,Rphi .559088280290+2*.296847404346=1.1527830890; n24=n12×n12 twin with line? Also n24=(n12×n6min)×...? Need n12×n6min=n18; (n18)⊗n6min=n24 rank10,D1683*11=18513,Rphi .855935684636+.296847404346=1.152783088982. n24=n18×n6min same; n24=(n12)^2 rank8. Report which product is best additive record n24 (likely lowest Rphi among these; n12²1.11818 lower than alternatives1.141/1.153) and all candidate values. (n24 could mean tensor four n6 blocks rank12,D14641,Rphi4*.296847=.1.1873896; also report if easy.)
Any order permutations may lower product Rphi; use given optimized bases/orders; note additive values for contiguous products.

## Worker assignments

1. **w1:** locate/verify K6min/K9C1/K3; construct n15/n18/n21/n24 products; exact rank/hitting all nonzero codewords/D-trie/Rphi/R2/RJ/Rfull; report new records vs old.
2. **w2:** independent verification/evaluator of all products, hitting/D/rank/additivity and n24 options; report.
3. **w3:** tensor product theory rank/hitting/D/Rphi additivity; record comparison; no overclaim.
4. **w4:** independent compute all products incl n24 alternatives and any order variants/best; exact validate; report.
5. **w5:** PTC audit independent products/records rank/hitting/D/Rphi; PASS/FAIL.

## Deliverables

Root `PHASE63_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
