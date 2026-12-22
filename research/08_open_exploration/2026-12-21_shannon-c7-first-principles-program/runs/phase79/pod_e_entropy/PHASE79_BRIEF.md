# Pod E — Phase 79 brief (goal round78; timeline solve-phase79, team board full): additive lattice refresh from CURRENT n21 D7721 .9468978101681209 and n24 1.0993884731214152

Write ONLY under `runs/phase79/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## Task

Construct and verify contiguous direct-sum tensor products (block diagonal) using CURRENT n21 D7721 record and best lower records (K rows below). Products are order-independent for Rphi/R2/RJ/Rfull/HminusL/Ea/target additive; Cfull,Z multiplicative; rank,n,D additive/product; hitting all nonzero product. Need full-kernel D verification (MITM/DP or exact Cartesian D sets) and rank/hitting; exact metrics; compare old lattice records and state whether each improves.

Required:
- **n27=n21(D7721)⊕n6best**: n21 D7721 Rphi .9468978101681209; n6 best Rphi .29684740434135826,rank2,D11,piv[0,1] K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]] (audited earlier). Expected n27 Rphi ~1.2437452145094792 (brief ~1.243745214514) vs current n27 1.246573236341 => IMPROVES by ~.002828.
- **n33=n21⊕n12D153** (n12 Rphi .5590882802896195,rank4,piv[0,1,2,3],D153) expected ~1.5059860904577404.
- **n36=n21⊕n15D563** (n15 Rphi .6874849560509868,rank5,piv[0,1,2,5,9],D563) expected ~1.6343827662191077.
- **n39=n21⊕n18D2069** (n18 Rphi .8201487036600299,rank6,piv[0,1,2,3,5,9],D2069) expected ~1.7670465138281508.
- **n42=n21⊕n21(D7721)** expected ~1.8937956203362418.
- Also verify current **n24=n21 D7721⊕line(1,2,3)** (D23163) gives range 1.0993884731214152–.121775 (additive line Rphi .1524906629536505 or computed exact). AVOID n30 (n21+n9 worse than current n15²).

CURRENT n21 D7721 K rows (canonical RREF,rank7,piv[0,1,2,3,4,7,11],bad0/823542,D7721):
`[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]`
Rphi w5 Decimal100 .946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413943,float .9468978101681422–.9468978101681209; R2 .603579007196691502605955030338760181368154087487617168389570952422597646406380635837404626242819870; RJ .4161688672918792786209726800968356986267467011147059835250123607050599740894038; Rfull−.4681753191386679509832385859483783818750661664517902055553542441043779807158119; Ea7.4952505068511135,target4.4136727443008965,Cfull .019341592981390? true w2 .019341592981391726,Z7.832192218161073 (use computed/delivered). Note Rphi/R2 order-sensitive tiny; use exact Decimal/additivity with consistent definition; report float and Decimal where possible.

N12 D153 K rows (`runs/phase65` etc; canonical piv[0,1,2,3]):
`[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]` (D153,rank4,Rphi .5590882802896195,R2 .3340663669789712,RJ .25179456745263584,Rfull−.14440468029020392).
N15 D563 K rows:
`[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]` (D563,rank5,Rphi .6874849560509868,R2 .42503544806341464,RJ .30796384157479,Rfull−.2749749750577495).
N18 D2069 K rows (canonical piv[0,1,2,3,5,9]):
`[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]` (D2069,rank6,Rphi .8201487036600299,R2 .5210083565049737,RJ .3715502260715797,Rfull−.3661345472349429).
N6best above; line L(1,2,3) rank1,D3,Rphi .1524906629536503,R2=.RJ=Rfull .08125121108865302,HminusL .2940346353704522. Verify exact K factors from phase77 root/audited prior records before use.

## Deliverables

Root `runs/phase79/pod_e_entropy/PHASE79_RESULTS.md/json` (and BLOCKER/LEDGER/ROSTER/POD_REPORT optional concise), brief; members README/submission/scripts/outputs. w1 construct/verify full products and metrics; w2 independent verification/products; w3 factors audit/old record comparisons; w5 PTC audit.
