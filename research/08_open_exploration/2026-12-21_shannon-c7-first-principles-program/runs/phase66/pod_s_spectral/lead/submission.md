# Pod S lead submission — Phase 66 (timeline solve-phase66)

- Same five workers under runs/phase66/pod_s_spectral/.
- **NEW n18 ADDITIVE Rphi RECORD .8544368358573374 from n15new⊕L3(1,2,3);
  independently verified w1/w2/w4/w3/w5; improves Phase63 n18
  .8559356846309822 by .00149884877364; beats old n9² .8593655822778619 and
  old D141+n6 .866100712543; still above n15new .701946/n12 .559088/n9
  .429682791149; Rphi positive/no Rphi≤0.**
- n15new factor (late Phase65 w1 state b, w5 verified; supersedes Phase63 product
  n15 .7115789432432673): K15 rows [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
  [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
  [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]],identity.
  rank5,hitting16806 bad0,D539,Z4.349988393135243,Rphi .7019461729036869
  (w5/w4 .7019461729036856;w2 .7019461728973959),R2 .4291714627587324,RJ
  .3182126942523338,Rfull−.1876798872364409,Ea5.026707944855289,target
  2.9600403388104226,Cfull.06251426854509566;MI4ln7;b* margin .571280043658;
  Iq15.028887974890,ratio21.410314; vs product n15 −.009632770340,vs old
  D141⊗H3 .7217439711627707 −.019797798259; R2 rises +.013853884691 vs product;
  target+.137454134>Ephi+.127821364⇒Rphi lower.
- n18 K18 rows = n15new five rows padded3 zeros + [0^15|1,2,3]:
  [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5,0,0,0],
   [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0,0,0,0],
   [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0,0,0,0],
   [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0,0,0,0],
   [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0,0,0,0],
   [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
  rank6,hitting117648 nonzero bad0,D=539×3=1617,Z=5.83694656835274; Rphi
  .8544368358573374 (w1 .8544368358573391,w4 .8544368358573444,w2
  .854436835850136 diff~7e−12,w3 .8544368358573348,w5 .8544368358573391),R2
  .5104226738473852,RJ .3994639053409452,Rfull−.1064286761477891,Ea
  5.79095590796649,target3.4100773858161406,Cfull.036748836647732874;EC
  [.533201219,.559679249,.595346567,.859303957,.546201483,.968896465,1,
  .562937539,1,1,.828772511,1,1,1,1,.587847183,1,1];additivity diff≤4.1e−14
  (w1),1.02e−14(w2),~1e−14(w4). **w5 early predicted target3.719847112 was
  WRONG typo; corrected target3.41007738581614 matches actual.**
- w1 independent direct product stats vs factor sums ≤4.1e−14; other additive
  candidates n21 n15new⊕n6min D5929 .998793577245 > current n21 .988771071439;
  n21 n15new⊕2L3 D4851 1.006927498811>current; n24 n15new⊕n9bestRphi D22099
  1.131628964053>current n24 1.118176560579; n27 n15new⊕n12new D82467
  1.261034453193; n30 n15new² D290521 1.403892345807; no better additive
  product;n18new best n18. docs present.
- w2 own MITM D15=539,D18=1617,Rphi .854436835850136,R2 .5104226738474202,
  additivity diff1.02e−14; all8 hitting lines equal;153 swaps+100 random full18
  perms no Rphi improve,bestRphi identity,bestR2 order .33838757806283626
  perm[7,0,11,3,17,5,9,4,12,2,16,14,6,10,1,8,13,15],Rphi.9892749896575475
  tradeoff;n24 direct eval omitted int64 overflow at7^24;n27/n30 pred only.
- w4 independent MITM n18 D1617,rank6,hitting117648 bad0,Rphi .8544368358573444,
  R2 .5104226738473847,RJ .3994639053409448,Rfull−.10642867614778861,Ea
  5.79095590796649,target3.4100773858161406,Cfull.03674883664773286;additivity
  ~1e−14;landscape no further additive improvement;all8 L3 lines equal;docs present.
- w3 structure D539,Z4.349988393135242,hist,EC/Elog/Ephi/gap.272774710,h;rank5,
  first9=5,last6=4,MI4ln7;mechanism target+.137454134>Ephi+.127821364⇒Rphi
  −.009632770,Elog+.151308019⇒R2+.013853885,gap−.023486655;n18 new .8544368358573348
  per-symbol.047468713103185;b* margins n15 .571280043658,n18 .723765169950;
  Iq n15 15.028887974890 ratio21.410314;n15 below n9 needs38.79% cut;no theorem
  forbids/no evidence;landscape n12new-based wins longer n;docs present.
- w5 semi-audit final **pass:true,audit_complete:true**: w1/w2/w4/w3 outputs
  present; new n18 independently verified rank6,hitting117648 bad0,D1617,Z
  5.83694656835274,Rphi .8544368358573391,R2 .5104226738473843,RJ
  .39946390534094256,Rfull−.1064286761477895,target3.4100773858161415,Cfull
  .03674883664773286; corrected early target typo; other combos worse n21/n24;
  no Rphi≤0;semi-audit only no full3^18 beyond factor product.
- Open: new n18 .8544368358573374,D1617;n15new .7019461729036869,D539;n24 direct
  omitted int64 overflow;n27/n30 pred only;no n18 local edits/shears;full18 order
  exhaustive not done;no better additive;global min not proven;Rphi positivity/
  all-n proof absent;float64 only;no exact/interval cert;no finite-only Θ claim;
  corridor unchanged.
