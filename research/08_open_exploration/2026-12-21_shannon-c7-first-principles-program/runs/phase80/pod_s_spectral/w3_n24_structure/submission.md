# W3 Phase-80 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase80, tree-6be26c8968d658d3). **Scope:** only `runs/phase80/pod_s_spectral/w3_n24_structure/`. No git/installs/pycache/outside writes. Pinned Python used. Full-kernel MITM/direct D rebuild always; no D-slicing.

## 0. Current n24 reproduced/structure

K24=current n21(D7721)7 rows padded3 zeros+[0^21|1,2,3]; canonical RREF **pivots[0,1,2,3,4,7,11,21]**,free cols[5,6,8,9,10,12,13,14,15,16,17,18,19,20,22,23] (16 free; RREF degrees8×16=**128**); rank8; hitting5764800 bad0; sign stabilizer exact4(M block±I21×L±I3),orbit2^24/4=**4194304**.
Rank/MI profile (k first cols|last24−k): k=21 rA7,rB1⇒**MI(21|3)=0 product**; k=3:3,8 MI3ln7;k=6:5,8 5ln7;k=9:6,8 6ln7;k=12:7,8 7ln7;k=15:7,7 6ln7;k=16:7,6 5ln7;k=18:7,4 3ln7. Only natural21|3 is product; other cuts positive MI.
Full-kernel D direct D21×D3=size **23163**,wt hist [1,0,0,4,6,12,24,56,88,180,346,500,826,1214,1702,2466,2868,2974,3258,3100,2144,1022,312,56,4]; full lexsort trie:
**D23163,Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571838,Rphi1.0993884731217713,R2.6848302182853461,RJ.4974200783805376,Rfull−.3869241080500121;gap.414558254836425;per.045807853880.**
Additivity vs n21+L: Rphi 1.0993884731217713 vs1.0993884731217692(diff~2e−15); R2 .6848302182853461 vs.6848302182853455; Cfull .019341592981391726×.5878471827791364=.011369900944571838; Rfull−.3869241080500121 vs−.46817531913866617+.08125121108865258. **Arbitrary reorder/non-additive edit breaks product changes D (local D19491–29201); only interleavings preserving internal factor order invariant.**
EC=[.50941793,.55917868,.53311510,.55904501,.54118775,.60383271,.89797453,.80501961,.54958568,.78442377,.93424452,.98889928,1,1,1,1,1,1,1,1,1,.58784718,1,1]: nondeg1–12,22; deterministic13–21,23–24; near-det7 .897975,11 .934245,12 .988899.
Elog sum5.017251751497589+.5312882580943702=**5.548540009591959**; Ephi sum n21 5.360570554469+ L .602527710=**5.963098264? exact in JSON**; gap levels n21+L sum**.414558254836425**; h=n21 h21+[.452515361,−.150012349,−.150012349] sum1.099388473121771=Rphi; negatives7,11–21,23,24; positives1–6,8–10,22.
**b* margin=1.047266532893792>0** (additive N.8947814065939035+L.15248512629986516; direct EC/EC2 formula). **Iq23.91857551061478** order-invariant,ratio**21.756254586422**.

## 1. Local single-entry probe FULL K24 (60)

60 random single-entry changes canonical free cols,rows0..7,new≠old; **full-kernel MITM D rebuild12+12 signed halves + full hitting all5,764,800 rank8 coefficients per candidate**:
- **44/60 valid(73.3%)**,16 invalid; valid D19491–29201 (base23163).
- **None lowers Rphi below1.099388473122; 0 equal; all44 strictly worse Rphi1.110225090792–1.390165873788.**
  * best distinct trial46 [7,12]0→2,D28815,Rphi**1.11022509079217**,R2.6977051335052584,Rfull−.5671011581899421;
  * trial57/41 [7,18]0→5/0→2,D28701,Rphi1.111393439877168–.877169,R2.699093241480842;
  * trial39 [7,20]0→5,D28875,Rphi1.112622731280779,R2.700553754630187;
  * trial19/45 [4,16]6→1,D22695,Rphi1.113906952699856,R2.7040587052258482.
- **Min local R2 .6665601714245533** at trial49 [0,17]0→2,D23163,Rphi1.117566458087305,Rfull−.38778773698834357 — **R2 lower than base .6848302182853461 by −.018270046861**,Rphi higher+.018177984966. Other R2-down: trial50 [2,23]0→5,D23103,Rphi1.176070430574556,R2.6692544988370939; trial42 [1,23]0→2,D23745,Rphi1.2796004211855845,R2.6708634394544131. Local moves trade Rphi/R2; trial49 near-base D.
- Full-kernel probe covers nonproduct entries; immediate neighborhood no lower Rphi.

## 2. All276 swaps from current order (full D)

All276 transpositions of24 coords exact full D23163/trie:
- **Best swap[9,10] Rphi1.0993884731217713,R2.6848302182853461 — equal current(symmetry/equivalence), no lower.** Current order strict/tied local optimum vs all276 single swaps.
- Greedy multi-step swap hillclimb: step0 best[9,10] tied, no improving swap, chain stops immediately.
- Random10 full orders minRphi**1.369704798334**,all much worse.
- w2/w4 swap[9,11] is among all276 and not better; n21 block9↔11 propagated as n24 positions9↔11 does not lower.
- Order changes Rphi/R2/RJ/EC/Elog/Ephi only; target/Ea/Rfull/Cfull/D invariant (r(d) weight-only). Next: two-swap/insertion/reversal/block/uphill SA; non-additive edits change D.

## 3. Bounds/Rphi≤0/limits

Rphi≥R2 strict gap.414558254836; equality iff uniform conditionals; nonuniform/near-det⇒strict.
b* margin current1.047266532894>0; no universal/all-n proof.
Iq23.91857551061478,ratio21.756254586422; no universal Iq≤C Rphi proof.
Rphi≤0 no candidate; negatives7,11–21,23,24 offset positives1–6,8–10,22; Rphi1.099388>0; Rphi≤0⇒R2≤0.
n24 below n9 .429682791149 needs**.669705681972(~60.9%)** cut from1.099388473122; no theorem/no evidence. per.045807853880 vs n21 M.045090372865 vs N.045563816870 vs n9.047742532; no evidence. No all-n; finite only.

## 4. Guidance w1/w2/w4

1. Current n24 is product n21(D7721)⊕L3; order identity strict/tied local optimum over all276 swaps and all60 full-kernel single-entry edits(no lower Rphi). Continue two-swap/insertion/reversal/block order moves/uphill SA; random far worse(min1.3697). Propagated n21 reorders break product invariance unless interleavings preserve internal order; order affects Rphi/R2/RJ/EC only.
2. Deep multi-entry/anneal/row adds/crossover from full K24; non-additive edits change D(19491–29201) and sometimes lower R2(trial49.666560 vs base.684830) at Rphi cost; seek simultaneous Rphi/R2 reduction. Additive baseline strong.
3. Factor lever: n21 M D7721 per.045090373 best; improving M propagates n24=M+L,n45,n42,n48; L per.050830221 weakest; all hitting F7^3 lines equal .152490663, partner improvement unlikely via L; nonproduct24D coupling/shears may beat additive.
4. Target/EC reshaping: nondeg1–12,22,near-det7 .897975,11 .934245,12 .988899; h negatives7,11–21,23,24,positives1–6,8–10,22.
5. Track Rphi≥R2 gap.414558255;b* margin1.047266533 positive;Iq ratio21.756254586; no Rphi≤0/all-n; no finite-only Θ.

## Files

- `scripts/01_n24_probe.py` → `outputs/01_n24_probe.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict/gaps

**Verified/computed:** current n24 rank8,pivots[0,1,2,3,4,7,11,21],free16,degrees128,MI21|3=0,other cuts positive;sign stab4/orbit4194304;D23163,Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571838,Rphi1.0993884731217713,R2.6848302182853461,RJ.4974200783805376,Rfull−.3869241080500121,gap.414558254836425,per.045807853880,b* margin1.047266532894,Iq23.91857551061478,ratio21.756254586422;full EC/Elog/Ephi/h;additivity~2e−15;arbitrary reorder/non-additive edits changeD. **Local60 full kernel:**44 valid,0 equal,44 worse Rphi,none lower;best distinct1.110225090792;minR2.666560171425 atRphi1.117566458087(R2−.018270,Rphi+.018178). **All276 swaps:** no lower(best[9,10] tied current);greedy stops step0;random10 min1.369704798334;current single-swap local optimum. **Limits:** no two-swap/anneal/shear yet;no Rphi≤0/all-n;no finite-only Θ claim;corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
