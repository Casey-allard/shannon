# LEDGER (Phase 76) - Pod E, solve-phase76

| ID | Item | Results | Status |
| :--- | :--- | :--- | :--- |
| N1 | NEW BEST n21 | K rows in root; rank7,piv[0,1,2,3,4,5,12],bad0/823542,D7633,Rphi .9594114929005704,R2 .6098371161027787,RJ .43517918826398105,Rfull−.4941434901343835,Ea7.5394859840172535,target4.439721362652061,Cfull .019340037063971798,Z7.832192218161072; beats current baseline .9606797317418057 by.0012682388412353; original baseline .9694505041325705 by.010039011232. | w2 exact stats + w1 states independently; w5 full audit pending |
| T1 | Pareto vs original baseline | R2 .6098371161027787 BETTER original baseline .6110491316828526 by−.00121201558 and current baseline .6198393001165323; RJ .43517918826398105 better baseline .43623425454101294 by−.001055066277; Rfull slightly more negative better; positive above n9/no≤0/negativeR2. | Pareto improvement over original baseline |
| A1 | search/audit | w2 n_records1016,n_unique_rref704,n_exact_reevaluated59,n_exact_fail0; w1 six order/anneal/colsa states best .9594114929005704–13; w3 baseline/guidance; w5 baseline+order neighborhood761 orders0 better current baseline, peer candidates collected .959411; full audit pending. | audit partial |

Verdict: NEW BEST n21 Rphi .9594114929005704(D7633,rank7,piv[0,1,2,3,4,5,12],bad0/823542) from w2 deep search and w1 states; beats current baseline by.0012682388412353/original by.010039011232; R2/RJ/Rfull now also better than original baseline => Pareto improvement over original D7317 baseline; w5 full independent audit/w2 validation JSON/docs pending; finite stochastic not global proof; no all-n proof/no unconditional Theta; corridor unchanged; EOH out of scope.


W3 INTERIM CONFIRMATION: prefix-aware order search independently found same new best via coordinate permutation only, order [0,1,2,3,4,5,19,8,17,9,15,11,14,6,10,16,13,12,18,7,20]; RREF piv[0,1,2,3,4,5,12],rank7,bad0/823542,D7633 set-equal; exact Decimal80 Rphi .9594114929005699532261769820302845518244489518622456092255690806293326477308866,R2 .6098371161027770613033066887729689113298733734142456776913279612406560177503310,RJ .4351791882639805989595456617570010167852538844265005966795146198585598663224204,Rfull unchanged−.4941434901343840…; chain4/6 SA;03 checks pass incl independent MITM relabel+hitting; K_RREF matches w2; docs pending.
