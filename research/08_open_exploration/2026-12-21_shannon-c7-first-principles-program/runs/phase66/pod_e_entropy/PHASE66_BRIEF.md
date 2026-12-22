# Pod E — Phase 66 brief (goal round 65; proceed under timeline solve-phase66, no new team task): construct n15new(.701946172904,D539)⊕line and verify new n18 Rphi ~.854436835858, rank6, D, hitting; check additive combos n18/n21/n24

**Timeline tree-6be26c8968d658d3. Write ONLY under `runs/phase66/pod_e_entropy/` (workers only members/<name>/).** Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## n15new record (PHASE65_SYNTHESIS)

RREF order0..14:
`[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]`. Verified rank5,pivots[0,1,2,4,5],hitting bad0/16806,D539,Rphi `.7019461729036891`,R2 `.429171462758733`,RJ `.31821269425234`,Rfull `−.18767988723644`,Ea5.026707944855289,target2.960040338810423,Cfull .062514268545096,H−L1.47017317685226. Beats additive n15 .7115789432432664 by .00963277033958; positive above n9 .429682791149.

## Task

1. **n18new = n15new ⊕ line L=(1,2,3)**: construct block rows `[n15new rows |0^3]` + `[0^15 |1,2,3]`; verify rank6, hitting all7^6−1=117648 nonzero bad0 (brute/structural), D=539*3=1617 via full D-trie/enum, exact Rphi/R2/RJ/Rfull/H−L. Predicted additive Rphi `.7019461729036891+.1524906629536505=.8544368358573396`,R2 `.429171462758733+.081251211088653=.510422673847386`,RJ `.31821269425234+.081251211088652=.399463905340992`,Rfull `−.18767988723644+.081251211088653=−.106428676147787`,H−L1.764207812222712. Beats previous n18 newest `.8559356846309742` by ~.00149885. Verify exact.
2. **Additive combos n18/n21/n24** using n15new,n18new,line,K6_Rphimin(rank2,D11,Rphi .2968474043413578,R2 .17195478994956348,RJ .14589101945006466,Rfull .04817111107854677),n9C1(rank3,D41,Rphi .429682791149131,R2 .2614514876514813,RJ .20262957313767127,Rfull−.047144442520557384),n12D153(newest .559088280290,D153). Compute exact rank,D,Rphi,R2,RJ,Rfull,H−L and hitting for:
   - n21 options: n15new⊕n6min (rank7,D539*11=5929,Rphi~.998793577245,R2~.601126252708); n15new⊕line⊕line=n18new⊕line (rank7,D539*9=4851,Rphi~1.006927498811); compare old n21 absolute record `.9887710714387481` (D153×C1) — new n15n combos appear ABOVE current n21 record; report whether any new n21 additive combo beats .9887710714387481 (likely none).
   - n24 options: n15new⊕line⊕n6min=n18new⊕n6min (rank8,D539*3*11=17787,Rphi~1.151284240199); n15new⊕n9C1 (rank8,D539*41=22099,Rphi~1.131628964053); n18new² (rank12,D1617²=2614689,Rphi~1.708873671715); old best n24 D153²1.1181765605792; report which additive n24 lowest among these/current best; likely D153² remains best.
   Exact values/rank corrections; no overclaim. 3. Deliver root PHASE66_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json, brief; members README/submission/scripts/outputs.
