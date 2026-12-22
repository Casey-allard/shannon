# Pod S — Phase 60 BLOCKER/HEADLINE (task-240, tree-6be26c8968d658d3)

**NEW n12 R_phi RECORD .5650165430592486 (D153) found by w2 evolutionary/anneal
search, independently verified by w5 and lead; beats old D141 record
.5692533082091198 by .00423676515. Still above n9 .429682791149129; Rphi
positive, no Rphi≤0; R2 positive .3432971489908265.**

**Witness full4×12 RREF rows overF7, order as given:**
`[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]`.
**rank4; hitting all2400 nonzero bad0; D=153,Z3.241831803464918.
Rphi=.5650165430592486 (w2); w5 p36.stats .5650165430524439; lead fast_stats_m3
.565016543052451 (difference~6.8e−12 rounding). R2=.3432971489908265/
.34329714899082653; RJ .25736918678560894; Rfull−.14757344989641386;
Ea4.034708077850381; target2.3758887122106733; Cfull.10770974002124675.
EC=[.5567064338431019,.5918465348337796,.5416174782452955,.9248320761911815,
.5479046517551005,.7945015207451235,1,1,1,1,1,1].** Beats old .5692533082091198
by .00423676515 (0.744% relative); above n9 .429682791149129 by .13533375191;
no Rphi≤0/no R2≤0. Interim .565031875670976 superseded. Files
w2_global_random/outputs/{01_search.json,02_witness_verified.json,03_summary.json},
README/submission present.

w2 search: scripts01_search.py,52.4s,**11973 valid hitting evals,11973 distinct
hitting subspaces**; seeds D141,D149,D171,Kstar²,K6r²;3500 random coordinate
perms;12 random penalty-annealing trials→3 novel random hitting subspaces(best
.749081256683 worse); annealing rejection-walks5 seeds×4 reps×900 steps single-
entry/column-swap SA. Best improved .56506157→.56503188→.565016543059. Final
record from **anneal2 K6r² lineage** (block tensor seed). Best sampled R2
.02766333635717766 at separate K (positive; above Phase46 negative R2; not
target). w2 direct3^12+trie_lib matches; docs present.

w4 independent evolutionary: own evaluator/hitting checker/RREF;4 seeds×2
restarts×140 mutations:452 evaluated,452 valid hitting,438 unique subspace/
order states,wall18.5s. Best Rphi .5692533082091193 vs old .5692533082091198
delta−4.4e−16 rounding noise genuine_below_record false;D141,R2.3415892356811643,
RJ.2683432305131226,Rfull−.047301849339272284;no Rphi≤0. **Bonus new low
positive R2 .0005645459703491618 at D171 candidate:** Rphi.5987458024108716,RJ
−.08322629035091245,Rfull−.20070418698672698,E4.128111492897207,target
2.4308904905821866,Cfull.10750839906863438; K rows [[1,0,4,1,1,2,0,0,6,5,0,4],
[0,1,2,2,5,3,0,0,2,0,0,2],[0,0,0,0,0,0,1,0,1,4,0,5],[0,0,0,0,0,0,0,1,2,5,4,3]];
rank4,hitting2400 bad0; positive R2 not global min, Rphi not target. w4 did not
find w2 record (452 eval budget). docs/output present.

w3 theory complete: hitting columns v_j∈F7^4,∀nonzero c ∃j c·v_j∈{3,4} ⇔24
affine hyperplanes cover2400 nonzero c ⇔K∩A^12={0},A=F7\{3,4},|A|=5; strong
global not generic random. rank profiles D141 first9=4,last3=3 MI3ln7;D149/D171
first9=4,last3=2 MI2ln7;pure shear first9=3,last3=2 MIln7;hitting not tied
fixed profile. GL4 row invariance |GL4(7)|27,811,094,169,600; canonical RREF.
Column sign flips±1 size4096 preserve hitting/D/weights/conditionals/Rphi/R2/
RJ/Rfull fixed order;D141 sign orbit2048,stabilizer2. Coordinate perms S12
preserve hitting/D/target/Rfull,Rphi order-dependent. Other λ∈F7* not alphabet
sym. rank4 subspaces Gaussian binomial[12 choose4]_7≈1.3197383365348436e27;sign
quotient upper~3.2e23. D141 low Rphi high target+small gap+6 deterministic
tail levels; no universal lower bound. n12 below n9 needs.135334 cut from new
record; no theorem forbids. Search design canonicalize,[I4|A]/block/high-MI
profiles,column mutations v_j→v_j+δe_i/replace/swap+hitting repair,order
hillclimb,CP-SAT/backtracking or penalty annealing,diversity GL4/sign,validate
direct; Rphi≥R2 rigorous. docs present.

w1 running at wrap: evolution.log,state iters12000/proposals12045/valid6076/
unique4096,seconds15.64,best old D141 Rphi.5692533082091233; no final README/
submission/archive completed/audited; fallback docs. Final new record from w2
supersedes.

w5 audit final **pass:true,audit_complete:true** on w2 record: rank4,hitting
2400 bad0,D153,Z3.241831803464918,p36.stats Rphi.5650165430524439,R2
.34329714899081676,RJ.2573691867855956,Rfull−.14757344989641386,Ea
4.034708077850381,target2.3758887122106733,Cfull.10770974002124672; matches
within~6.8e−12; new record beats old by.00423676516; above n9 .429682791149129;
positive/no≤0. w4 from summary;w3 qualitative;w1 no completed archive;semi-
audit caveat w2 witness independently recomputed,evolutionary path not
independently reproduced;no finite-only Θ.**Open:** new record .5650165430592486
verified; still>n9 .429682791149129;no Rphi≤0/no new negative R2;global minimum
not proven;w2 search11973 evals/52s not exhaustive;w1 no final archive;
evolutionary path not independently reproduced;Rphi positivity/all-n proof
absent;float64 only;no exact/interval cert;no finite-only Θ;corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954.
