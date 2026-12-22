# Pod S lead submission — Phase 70 (timeline solve-phase70)

- Same five workers under runs/phase70/pod_s_spectral/.
- **TWO NEW ADDITIVE Rphi RECORDS from CURRENT n18new D2069
  `.8201487036600299` (Phase69 PodE w2, w5 verified).**
- **n21 = n18new(D2069)⊕L3: Rphi `.9726393666136804`,D6207,rank7,hitting all
  823542 nonzero bad0,Z7.8321922181610715; R2 `.6022595675936267`,RJ
  `.4528014371602320`,Rfull−.2848833361462903,Ea7.124091387305716,target
  4.195111018013183,Cfull.020035938722389516.** Full K21=first6 K18 rows padded3
  zeros+line row[0^18|1,2,3]. w4 direct .9726393666137092,w1 .6137012,w2
  .6160051 rounding; additivity diff≤2.71e−13. **Beats prior n21
  .9843323603923446 by .011692993778664.**
- **n24 = n18new(D2069)⊕K6min: Rphi `1.1169961080013877`,D22759,rank8,hitting
  all5764800 nonzero bad0,Z10.509473441956603; R2 `.6929631464545368`,RJ
  `.5174412455216435`,Rfull−.31796343615639613,Ea8.130234981800394,target
  4.787591356837741,Cfull.011451575952486567.** Full K24=first6 K18 rows padded6
  zeros+K6min2 rows padded18 zeros. w4 direct1.1169961080013744,w1
  1.1169961080013922,w2 additive1.1169961080096842 rounding; w2 n24 direct
  int64 overflow but additive/direct-sum theorem,w1/w4 direct hitting counts.
  **Beats prior n24 1.1171677472001178 by .0001716391987301.**
- n18new baseline K18 RREF identity rows pivots[0,1,2,3,5,9]:
  [[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],
  [0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],
  [0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]];
  rank6,hitting117648 bad0,D2069,Z5.836946568352741,Rphi .8201487036600299(w5
  .0312;w1 .0317;w4 .0312;w2 .6631887 rounding),R2 .5210083565049737,RJ
  .3715502260715797,Rfull−.3661345472349429,Ea6.359843424194515,target
  3.7450739710074648,Cfull.03408358381113028;rankA9=5,last9=6,MI5ln7;hist
  {0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,12:274,13:412,14:414,
  15:262,16:104,17:24,18:2};gap.299140347155,per-symbol.045563816870 best factor,
  Iq17.841640005434 ratio21.75415254. Beats old n18 .839975619 by .019826915345;
  above n9 .429682791149; positive/no Rphi≤0. PodE w5 exact Decimal70 Rphi
  .820148703660028165857767889573380878146407734779547047446448609530270.
- Factors L3 rank1,D3,Z1.3418303776543588,Rphi.1524906629536505,R2
  .08125121108865302,RJ.08125121108865235,Rfull.08125121108865258,Ea
  .7642479631112007,target.4500370470057176,Cfull.5878471827791364; K6min
  [[0,0,0,1,2,3],[3,1,2,0,0,1]] rank2,D11,Z1.8005087623960394,Rphi
  .2968474043413578,R2.17195478994956304,RJ.14589101945006377,Rfull
  .04817111107854677,Ea1.7703915576058786,target1.0425173858302763,Cfull
  .33598508935985066.
- Other additive variants from n18new worse: n27=n18new+n9C1 D84829 Rphi
  1.2498314948091608>current n27 1.246573236341(worse.003258258468); n30=
  n18new+n12new D316557 1.379236983950>current n30 1.374969912102(worse
  .004267071848); n30=n18new+2K6min D250349 1.413843512343; n24=n18new+2L3
  D18621 1.125130029567>new n24; n36=n18new²1.640297407320; all8 hitting lines
  equal .1524906629536505,D3,rank1. **Final lattice:** n18 N .8201487036600299,
  D2069; n21 N+L .9726393666136804,D6207 NEW; n24 N+F1.1169961080013877,D22759
  NEW; n27 current B+A n15final+n12new1.246573236341,D86139 stays; n30 current
  B² n15final²1.374969912102,D316969 stays. No further additive improvement.
- w3 landscape: n18new rank6,pivots[0,1,2,3,5,9],rankA9=5,last9=6,MI5ln7,gap
  .299140347155; vs old n18 Rphi−.019826915345,R2+.014721697353,target
  +.216085544428,Ephi sum+.196258629083,Elog sum+.230807241781; per-symbol N
  .045563816870 best<B.045832330403<A.046590690024<C.047742532350<F
  .049474567390<L.050830220985; new n21 per .046316160315,new n24 per
  .046541504500; n27/n30 stay B-based (B+A per.046169379<N+C.046290055;B²
  per.04583233<N+A.045974566). Bounds Rphi≥R2 strict; N gap.299140347155;
  product gaps n21.370379799020,n24.424032961547. b* known B.542727519318,A
  .458254768046,C.4168408796,L.152485126292 positive; N b* not recomputed
  (needs per-level E[C²])—not claimed; products B+A/B² positive. Iq N
  17.841640005434 ratio21.75415254 highest known; no universal. Rphi≤0 no
  candidate/all positive; no n12 below n9; guidance deep anneal from N best
  per-symbol,nonproduct/lattice crossovers; no theorem forbids lower; finite
  evidence only;no all-n proof;docs present.
- w5 semi-audit final **pass:true,audit_complete:true**: n18new baseline
  independently MITM verified rank6,pivots[0,1,2,3,5,9],hitting117648 bad0,D2069,
  Z5.83694656835274,Rphi .8201487036600312,R2 .5210083565049715,RJ
  .3715502260713084,Rfull−.3661345472349442,Ea6.3598434241945165,target
  3.745073971007466,Cfull.03408358381113028; w1/w2/w4 new n21/n24 records
  verified; other variants worse n27/n30;w3 landscape verified;semi-audit only
  no huge full independent recompute beyond w1/w4;no Rphi≤0.
- Open: new n21 .9726393666136804,D6207 and new n24 1.1169961080013877,D22759
  verified w1/w2/w4/w5; n18 current .8201487036600299,D2069; all above n12/n9;
  global min not proven; w2 n24 direct int64 overflow but additive/direct-sum
  theorem,w1/w4 direct; n18new EC/b* not recomputed by w3; no global proof;
  Rphi positivity/all-n proof absent; float64 only; no exact/interval cert;
  no finite-only Θ claim; corridor unchanged.
