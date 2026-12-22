# Pod S — Phase 62 LEDGER (task-246, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| BT1 | w2 exact order DP | VERIFIED w5 semi | own DP4096 subsets3.14s min Rphi.5590882802865407 identity;alternate order[0,1,2,3,4,7,5,6,8,9,10,11] ties1e−15;dp values diff2.3e−12;R2-min order[0,9,3,4,1,11,2,5,6,7,8,10],R2.0637359215686839,Rphi.6807799100733;no order lower;docs present. |
| BT2 | w2 swaps/random/anneal/edits | VERIFIED w5 semi |66 swaps bestRphi identity,bestR2.13442345045716 perm[0,1,9,3,4,5,6,7,8,2,10,11];1200 random best identity;2500 anneal no improve;sign invariant;288 edits123 hitting best[1,11,3]Rphi.5590882802865402 vs base.5590882802865407 5e−13 tie not real;top edits tie;DP top5 edits no beat;greedy empty;250 row replacements11 hitting best.6169583 worse,D149;no lower/no≤0;docs present. |
| BT3 | w4 independent deep evolution | VERIFIED w5 semi |573 evals573 valid552 unique30.1s;8 seeds×2 restarts×80;best.5590882802896151 same NEW_D153 record−1.33e−15 roundoff;D153,rank4,hitting2400bad0,R2.33406636697896586,Rfull−.14440468029020392;no Rphi≤0;bestR2 in run D171 .013283;no new negative R2;docs present. |
| BT4 | w3 D153v2 structure | VERIFIED |D153,Z3.2418318034649185,hist;rank4,first9=4,last3=3,MI3ln7;EC/Elog/Ephi/h;two near-det levels6/8;mechanism vs oldD153:Ephi−.009267817,target−.003339554→Rphi−.005928263;Elog−.012570336→R2−.009230782;gap+.003303;b* margin.458254768;Rphi≥R2 strict;no Rphi≤0;docs present. |
| BT5 | w1 deep anneal | PARTIAL running |state evals2061,unique2039,46.03s,complete=false,best same NEW D153 .5590882802896218 rounding;no final docs/archive;no beat;fallback docs. |
| BT6 | w5 semi-audit | pass:true |pass true updated w2/w3/w4;no Rphi<.5590882802896164/no≤0;w1 pending;semi-audit only no full independent search recompute. |
| BT7 | Open | OPEN |Record .5590882802896164 holds;no lower/no≤0;still>n9 .429682791149129;global min not proven;w1 incomplete/no archive;DP tie2.3e−12;edits rounding only;no new negative R2;Rphi positivity/all-n proof absent;float64;no exact cert;no finite-only Θ;corridor unchanged. |

## One-line outcome
No genuine Rphi below NEW D153 .5590882802896164/no Rphi≤0; record holds. w2 exact order DP identity/tie optimal (alt order[0,1,2,3,4,7,5,6,8,9,10,11] tie1e−15),R2-min orderR2.06373592156868,Rphi.68078;66 swaps/1200 random/2500 anneal no lower;288 edits123 hitting best[1,11,3] .5590882802865402 5e−13 rounding tie;row replacements worse. w4 573 evals552 unique no lower .5590882802896151−1.33e−15;w3 D153v2 structure two near-det levels6/8,target/Ephi mechanism,b* margin.458255;w1 running partial evals2061 no archive;w5 pass true;float64;no all-n;corridor unchanged.
