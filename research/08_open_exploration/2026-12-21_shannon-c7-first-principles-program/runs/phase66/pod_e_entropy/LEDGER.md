# LEDGER (Phase 66) - Pod E, solve-phase66

| ID | Item | Results | Status |
| :--- | :--- | :--- | :--- |
| B1 | n15new | rank5,piv[0,1,2,4,5],bad0/16806,D539 MITM+direct agree,Rphi .7019461729036851,w1 .7019461729036878,R2 .42917146275873286,RJ .31821269425233,Rfull−.18767988723644047,H−L1.4701731768522612; w1/w2/w5 verified. | verified |
| N1 | NEW n18 record | n15new⊕line rank6,piv[0,1,2,4,5,15],bad0/117648,D1617,Rphi .8544368358573444 (w2 .8544368358573498,w1 .8544368358573329,additive .8544368358573396),R2 .510422673847398,RJ .3994639053409772,Rfull−.10642867614778817,H−L1.7642078122227125,Z5.83694656835274,Ea5.790955907966493,target3.4100773858161424; beats old .8559356846309742 by .0014988487736383. | NEW VERIFIED RECORD |
| C1 | n21/n24 combos | n21: n15new⊕n6min rank7,D5929,Rphi .9987935772450554,R2 .601126252708,RJ .464103713702,Rfull−.139508776158,bad0/823542; n18new⊕line rank7,D4851,Rphi1.0069274988109833,R2 .591673884936,RJ .48071511643,Rfull−.025177465059,bad0/823542; neither beats .9887710714387481. n24: n18new⊕n6min rank8,D17787,Rphi1.1512842401987609,R2 .682377463797; n15new⊕n9C1 rank8,D22099,Rphi1.1316289640529025,R2 .69062295041; neither beats D153²1.1181765605792; n18new² is n36 rank12,D2614689,Rphi1.7088736717321122. | no new n21/n24 record |
| A1 | audit | w1 products output PASS all products brute hitting; w2 combos output all_combos_ok True; w5 independent baseline+n18 audit status PASS 37 checks (w1/w2 docs present; w5 docs pending); w3 NO outputs final. | n18 record independently verified w5/w1/w2 |

Verdict: NEW n18 Rphi record .8544368358573 rank6,D1617,bad0/117648 beats prior .8559356846309742 by .0014988487736383; positive above n9. n21/n24 additive combos from n15new all worse than current records. w3 README pending/w1-w2-w5 docs pending; finite products not global proof; no all-n proof/no unconditional Theta; corridor unchanged; EOH out of scope.
