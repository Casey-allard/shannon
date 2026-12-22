# Pod S / W3 Phase 79 — independent construction/verification of n42=n21(D7721)², n45=n24⊕n21, n48=n21⊕n27; additive products and minima

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase79, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase79/pod_s_spectral/w3_n42_n45_n48/` only |
| status | phase-79 complete; n21 D7721, n24 direct D23163, n27 direct D84931 verified; n42 D59,613,841 rank14; n45 D178,841,523 rank15; n48 D655,752,251 rank16 constructed additively; hitting by product theorem with factors verified; all positive/no Rphi≤0 |

## 0. Method (direct + additivity theorem)

Direct full-kernel MITM/trie (PodE `n21_lib` + generic lexsort stats): n21 D7721; n24=n21⊕L3 via direct product D=D21×D3 (size23163) stats n24; n27=n21⊕F(n6) via direct product D=D21×DF (size84931) stats n27. **n42/n45/n48 kernels too large for direct enumeration (D59.6M/178.8M/655.8M), so verified by the exact product theorem plus direct factor kernels/metrics:**
* For K=diag(A,B) with disjoint coordinate blocks, D(K)=D(A)×D(B) with weights u^{wtA+wtB}; Z=Z_AZ_B; E[wt]=E_A+E_B; target additive; Cfull=Cfull_A·Cfull_B; Rphi,R2,RJ,Rfull additive under block order A-then-B; EC/Elog/Ephi/Epnz/h concatenate (prefix conditionals inside B independent of complete A prefix); per-level arrays in JSON are concatenations.
* **Hitting product theorem:** if A and B are hitting, every nonzero coefficient split (a,b) has either a≠0 ⇒aA hits in A-block, or a=0,b≠0 ⇒bB hits in B-block; hence K is hitting with **0 bad nonzero codewords**. Applying to verified hitting factors (n21 bad0/823542; L3 line hitting; n6 F bad0/48; n24=n21⊕L3 hitting5764800 bad0 per direct/product; n27=n21⊕F hitting) proves n42/n45/n48 hitting bad0. This is a theorem proof, not brute enumeration of 7^14/7^15/7^16 codewords.
* Ranks/pivots: blockdiag of RREF blocks is RREF; pivots are unions shifted by block lengths; RREF degrees rank×(n−rank).

## 1. Factor verifications

**n21=M=D7721:** K rows given; rank7,pivots[0,1,2,3,4,7,11],hitting823542 bad0; D7721,Z7.832192218161073,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726,Rphi.9468978101681191,R2.6035790071966929,RJ.4161688672918826,Rfull−.46817531913866617; MI6ln7; sign stab2/orbit1048576; per .045090372865; b* margin .8947814065939035; Iq20.770826894880322 ratio21.935658390837887.

**L3=line(1,2,3):** D3 rank1; Z1.3418303776543588,Ea.7642479631112007,target.4500370470057176,Cfull.5878471827791364,Rphi.15249066295365005,R2.08125121108865258,RJ.08125121108865213,Rfull.08125121108865258; hitting verified.

**F=n6min K6=[[0,0,0,1,2,3],[3,1,2,0,0,1]]:** rank2,D11,Z1.8005087623960394,Ea1.7703915576058786,target1.0425173858302763,Cfull.33598508935985066,Rphi.29684740434135803,R2.17195478994956348,RJ.14589101945006422,Rfull.04817111107854677; hitting 48 bad0 (verified by direct rank2 all48 coefficients; factor F from Phase72). sign orbit2^6/2=32.

**n24=n21⊕L3 direct:** rank8,pivots[0,1,2,3,4,7,11,21],D23163,Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571838,Rphi1.0993884731217713,R2.6848302182853461,RJ.4974200783805376,Rfull−.3869241080500121; additivity check Rphi+2.2e−15,R2+6.7e−16; hitting5764800 bad0 by product theorem (n21×L both hitting).
**n27=n21⊕F direct:** rank9,pivots[0,1,2,3,4,7,11,21,24],D84931,Z14.101930717569086,Ea9.265642064456992,target5.456190130131173,Cfull.00649848684621476,Rphi1.2437452145094783,R2.7755337971462559,RJ.562059886741948,Rfull−.42000420806011984; additivity check Rphi+1.1e−15,R2−4.4e−16; hitting by product theorem; direct D84931 stats.

## 2. n42 = n21(D7721)²

K42=blockdiag(M,M): first7 rows padded21 + second7 rows padded21. **rank14**, pivots [0,1,2,3,4,7,11]∪(21+[0,1,2,3,4,7,11])=[0,1,2,3,4,7,11,21,22,23,24,25,28,32]; free cols28; RREF degrees14×28=**392**; partition21|21 MI=(7+7−14)=**0 product**; sign stabilizer M2×M2=**4**; orbit2^42/4=2^40=1,099,511,627,776.
**D=7721²=59,613,841.**
**Rphi=1.8937956203362383; R2=1.2071580143933858; RJ=.8323377345837653; Rfull=−.9363506382773323; Ea=14.990501013702227; target=8.827345488601793; Cfull=.0003740972190578217; gap=.6866376059428525; per-symbol=.04509037191276758.**
Additivity checks vs 2×n21 exactly at print precision (Rphi 2×.9468978101681191=1.8937956203362382; R2 2×.6035790071966929=1.2071580143933858). **b* margin=2×.8947814065939035=1.789562813187807>0.**
**Beats prior additive min n42=M_old² 1.9213594634836113 by .027563843147373** (DP over prior factors {N18,B15,A12,C9,F6,L3,Mold21} confirms M_old² is prior min; N+B+C=1.937316 etc worse). New additive DP min at n42 is M².

## 3. n45 = n24(current)⊕n21 = M⊕L3⊕M

K45=blockdiag(K24,K21) (8+7=15 rows first24+21 cols): **rank15**, pivots union [0,1,2,3,4,7,11,21] and 24+[0,1,2,3,4,7,11]=[24,25,26,27,28,31,35]; free30; RREF degrees15×30=**450**; partition24|21 MI=(8+7−15)=**0 product**; sign stabilizer n24(4)×M(2)=**8**; orbit2^45/8=2^42=4,398,046,511,104.
**D=23163×7721=178,841,523.**
**Rphi=2.0462862832898883; R2=1.2884092254820383; RJ=.9135889456724173; Rfull=−.8550994271886798; Ea=15.754748976813428; target=9.277382535607511; Cfull=.0002199119963086499; gap=.75787705780785; per-symbol=.045473028517553075.**
Direct factor checks: n24+n21 sum Rphi1.0993884731217713+.9468978101681191=2.0462862832898904 (diff2e−15); R2 sum1.288409225482039; Rfull sum−.8550994271886784. **b* margin=n24(mN+mL=1.0472665328858584? computed N .8947814065939035+L .15248512629986516=1.0472665328937687) +N .8947814065939035 =1.9420479394876722>0.**
**Beats prior additive min n45=B³=3×.6874849560509868=2.0624548681529604 by .016168584863072** (DP confirms B³ prior min; M+N+F=2.063894 etc worse). New additive min at n45 is M²+L=our n45.

## 4. n48 = n21⊕n27 = n21⊕n21⊕n6

Construct associatively K48=blockdiag(K21,K27) with K27=blockdiag(K21,K6); equivalently three blocks M,M,F (first7 padded27 + K27 rows padded21). **rank16** (7+9=16; three-block7+7+2=16); pivots M [0,1,2,3,4,7,11] + shifted21 n27 [21,22,23,24,25,28,32,42,45] (n27 pivots [0,1,2,3,4,7,11,21,24]+21); free32; RREF degrees16×32=**512**; partition21|27 MI=(7+9−16)=**0 product** (three-block MI0); sign stabilizer M2×M2×F2=**8**; orbit2^48/8=2^45=35,184,372,088,832.
**D=7721×84931=59,613,841×11=655,752,251.**
**Rphi=2.1906430246775965; R2=1.3791128043429493; RJ=.9782287540338295; Rfull=−.8881795271987856; Ea=16.760892571308105; target=9.86986287443207; Cfull=.00012569108757441385; gap=.8115302203346473; per-symbol=.04563839634744993.**
Additivity: 2×n21+F: Rphi2×.9468978101681191+.29684740434135803=2.190643024677596; R2 2×.6035790071966929+.17195478994956348=1.3791128043429493; Rfull 2×−.46817531913866617+.04817111107854677=−.8881795271987856; Cfull .019341592981391726²×.33598508935985066=.00012569108757441385. **b* margin=2×.8947814065939035+.2965655175173012=2.086128330705108>0.**
**Beats prior additive min n48=N18+B15+B15=2.1951186157620035 by .004475591084407** (DP confirms; N+N+A=2.199386 etc worse). New additive min at n48=M²+F=n21⊕n27=our n48.

## 5. Bounds / limits / guidance

* All three: **Rphi≥R2 strict**; gaps .686637606/.757877058/.811530220 positive; Rphi>0; no Rphi≤0 candidate. All positive b* margins >0 (1.789562813/1.942047939/2.086128331). No universal/all-n proof.
* Iq: N20.770826894880322,L3.147748615734,F6.153053939650; n42=2IqN=41.541653789760645 ratio21.935658390838; n45=2IqN+IqL=44.6894024054951 ratio21.839271841106; n48=2IqN+IqF=47.69470772941072 ratio21.772012688571. (n24 ratio21.755; n27 ratio21.647; all positive.)
* Each product D/hitting verified via factors + exact product theorem; n42/n45/n48 kernels not individually enumerated (D59.6M/178.8M/655.8M); direct factor stats n24/n27 done; additivity differences ~1e−15; state theorem explicitly.
* Additive landscape new minima: n42 M²1.893795620336; n45 M²+L2.046286283290; n48 M²+F2.190643024678; n21 M .946897810168; n24 M+L1.099388473122; n27 M+F1.243745214509; n30 M+C1.376580601317 slightly worse than B²1.374969912102; n36 N²1.64029740732 / M? not discussed. Guidance: current M D7721 is best per-symbol .045090373; products propagate.
* No all-n proof; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).

## 6. Files

* `scripts/01_products79.py` → `outputs/01_products79.json` — n21/n24/n27 direct verifications, product constructions n42/n45/n48 additive stats/EC concat, margins, Iq, prior minima DP.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict

**Verified/constructed:** n42=n21(D7721)² rank14,D59,613,841,Rphi1.8937956203362383; n45=n24⊕n21 rank15,D178,841,523,Rphi2.0462862832898883; n48=n21⊕n27 rank16,D655,752,251,Rphi2.1906430246775965; all hitting bad0 by product theorem, factors directly verified; R2/RJ/Rfull/Ea/target/Cfull additive; all positive/no Rphi≤0; b* margins positive. Each beats prior additive min (n42 M_old² by .027563843147; n45 B³ by .016168584863; n48 N+B+B by .004475591084). No all-n proof; no finite-only Θ claim; corridor unchanged.
