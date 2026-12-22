# W3 Phase-79 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase79, tree-6be26c8968d658d3). **Scope:** only `runs/phase79/pod_s_spectral/w3_n42_n45_n48/`. No git/installs/pycache/outside writes. Pinned Python used.

## Method
Direct full-kernel MITM+trie via PodE n21_lib: n21 D7721; n24=n21⊕L3 direct D product size23163; n27=n21⊕F(n6) direct D product size84931. n42/n45/n48 use exact additive product theorem (D(K)=D(A)×D(B), weights additive; Z,Ea,target,Cfull multiplicative/additive; Rphi,R2,RJ,Rfull additive under block order; EC/Elog/Ephi/Epnz/h concat) plus **hitting product theorem**: if factors hitting, any nonzero coefficient split has nonzero factor block ⇒factor hits; so product hitting bad0 (not brute 7^14/7^15/7^16). Factors hitting verified: n21 bad0/823542; L3 line hitting; n6 bad0/48; n24/n27 product hitting. D too large for direct enumeration (59.6M/178.8M/655.8M); direct factor stats done.

## Factor values
**n21=M=D7721:** rank7,pivots[0,1,2,3,4,7,11],hitting823542 bad0; D7721,Z7.832192218161073,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726,Rphi.9468978101681191,R2.6035790071966929,RJ.4161688672918826,Rfull−.46817531913866617; per.045090372865; b*margin.8947814065939035; Iq20.770826894880322 ratio21.935658390838.
**L3=line(1,2,3):** D3,rank1,Z1.3418303776543588,Ea.7642479631112007,target.4500370470057176,Cfull.5878471827791364,Rphi.15249066295365005,R2.08125121108865258,RJ.08125121108865213,Rfull.08125121108865258.
**F=n6min K6=[[0,0,0,1,2,3],[3,1,2,0,0,1]]:** rank2,D11,Z1.8005087623960394,Ea1.7703915576058786,target1.0425173858302763,Cfull.33598508935985066,Rphi.29684740434135803,R2.17195478994956348,RJ.14589101945006422,Rfull.04817111107854677; hitting bad0/48.
**n24 direct:** rank8,pivots[0,1,2,3,4,7,11,21],D23163,Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571838,Rphi1.0993884731217713,R2.6848302182853461,RJ.4974200783805376,Rfull−.3869241080500121; addcheck Rphi+2.2e−15,R2+6.7e−16.
**n27 direct:** rank9,pivots[0,1,2,3,4,7,11,21,24],D84931,Z14.101930717569086,Ea9.265642064456992,target5.456190130131173,Cfull.00649848684621476,Rphi1.2437452145094783,R2.7755337971462559,RJ.562059886741948,Rfull−.42000420806011984; addcheck Rphi+1.1e−15,R2−4.4e−16.

## 1. n42=n21(D7721)²
K42=blockdiag(M,M); **rank14**, pivots[0,1,2,3,4,7,11,21,22,23,24,25,28,32],free28,degrees14×28=392,partition21|21 MI0,sign stab4,orbit2^40=1,099,511,627,776.
**D=7721²=59,613,841.**
**Rphi1.8937956203362383,R2 1.2071580143933858,RJ.8323377345837653,Rfull−.9363506382773323,Ea14.990501013702227,target8.827345488601793,Cfull.0003740972190578217,gap.6866376059428525,per.04509037191276758.**
b* margin2×.8947814065939035=**1.789562813187807>0**. **Beats prior additive min M_old²1.9213594634836113 by .027563843147373** (DP over prior factors confirms).

## 2. n45=n24⊕n21=M⊕L3⊕M
K45=blockdiag(K24,K21); **rank15**,pivots[0,1,2,3,4,7,11,21,24,25,26,27,28,31,35],free30,degrees450,partition24|21 MI0,sign stab8,orbit2^42=4,398,046,511,104.
**D=23163×7721=178,841,523.**
**Rphi2.0462862832898883,R2 1.2884092254820383,RJ.9135889456724173,Rfull−.8550994271886798,Ea15.754748976813428,target9.277382535607511,Cfull.0002199119963086499,gap.75787705780785,per.045473028517553075.**
b* margin N+L+N=**.1.9420479394876722>0**. **Beats prior additive min B³=2.0624548681529604 by .016168584863072** (DP confirms).

## 3. n48=n21⊕n27=M⊕M⊕F
K48=blockdiag(K21,K27) (K27=blockdiag(K21,K6)); **rank16**,pivots[0,1,2,3,4,7,11,21,22,23,24,25,28,32,42,45],free32,degrees16×32=512,partition21|27 MI0/three-block MI0,sign stab8,orbit2^45=35,184,372,088,832.
**D=7721×84931=655,752,251.**
**Rphi2.1906430246775965,R2 1.3791128043429493,RJ.9782287540338295,Rfull−.8881795271987856,Ea16.760892571308105,target9.86986287443207,Cfull.00012569108757441385,gap.8115302203346473,per.04563839634744993.**
b* margin2×.8947814065939035+.2965655175173012=**2.086128330705108>0**. **Beats prior additive min N18+B15+B15=2.1951186157620035 by .004475591084407** (DP confirms).

## Bounds/Iq/guidance
All: Rphi≥R2 strict; gaps .686637606/.757877058/.811530220; Rphi>0; no Rphi≤0 candidate; positive b* margins; no universal/all-n proof.
Iq: N20.770826894880322,L3.147748615734,F6.153053939650; n42=41.541653789760645 ratio21.935658390838; n45=44.6894024054951 ratio21.839271841106; n48=47.69470772941072 ratio21.772012688571; n24 ratio21.755; n27 ratio21.647.
New additive landscape minima: n21 M.946897810168; n24 M+L1.099388473122; n27 M+F1.243745214509; n42 M²1.893795620336; n45 M²+L2.046286283290; n48 M²+F2.190643024678; n30 M+C1.376580601317 slightly worse than B²1.374969912102. Current M D7721 best per-symbol.045090373; propagate.
No all-n proof; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.

## Files
- `scripts/01_products79.py` → `outputs/01_products79.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict
Verified/constructed n42 rank14,D59,613,841,Rphi1.8937956203362383; n45 rank15,D178,841,523,Rphi2.0462862832898883; n48 rank16,D655,752,251,Rphi2.1906430246775965; hitting bad0 by product theorem; additive R2/RJ/Rfull/Ea/target/Cfull; each beats prior additive min; all positive/no Rphi≤0; b* margins positive. n42/n45/n48 full kernels not enumerated directly (use factor direct stats+theorem). No all-n proof; no finite-only Θ claim.
