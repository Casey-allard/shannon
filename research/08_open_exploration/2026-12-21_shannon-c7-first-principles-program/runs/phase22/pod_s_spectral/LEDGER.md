# Pod S — Phase 22 LEDGER (task-135, tree-6be26c8968d658d3)

Statuses: VERIFIED, NUMERICAL, NEGATIVE, OPEN, NOT DONE. All writes under
`runs/phase22/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AI1 | Base values/identity | VERIFIED (w1,w2,w3,w4,w5) | C0*=.404881748688 gives H .002224737470,p_outer .002224811229,H×H .150591726; w3 C0*=.404881769889 gives H/p_outer tie .002224761133. Known R_full H.081251211089,p_outer2.184750497754,H×H.162502422178; target=Ea ln; all positive. |
| AI2 | w1 P3 multistart/vertices | NUMERIC NEGATIVE | 134 LP vertices min L.002224737470 H/support49,max.556905828,min support49;100 mixtures min H;60 H→vertex rays min .002429727(ε1e−4)>H. SLSQP valid: uniform .856718;H_eps .00222473744-.00222473746 H-type; valid random vertex starts .25848,.25973,.27855,.29272,.30192; valid mixture H/uniform. Invalid diverged status4/8 negative mass/huge negative L excluded. Best valid near-H .002224737436,p_min−1.12e−13,sum1,|Aeqp−b|8.7e−16,|W3p−m1|2.1e−17,support49,Rfull.081251211070; stricter vertices L≥.002224737470. |
| AI3 | w3/w4 P3 extremes | NUMERIC NEGATIVE | 40 random LP vertices all support125 min Q.405652633(Rfull.407263385); reweighted5 support125 min.380595123;200 Dirichlet mixtures56 low cosets minQ.05629744,max.78762 all>H; 56 cosets size49 baseline; p1⊗p2 L.463269207,p1³.607570697,uniform3.856718410,H×H.150591726; no product below H. |
| AI4 | P6 hyperplane minimizers | VERIFIED/NUMERIC NEGATIVE | condition all three magnitude classes; 19608 projective lines→29 signed-perm orbits→8 allowed; Z12.6035613368, counts81–105. All8 positive; min p_outer rep(1,1,2,2,3,3): C.017538288828,T1.858618357316,Rfull2.184750497754,L.002224811229. Others L .017458537,.037324736,.043340982,.087658387,.118173304,.174523201,.455370065(product); Rfull range2.110386811–2.192049443. |
| AI5 | P6 rays/second K/products | NUMERIC NEGATIVE | H×H→p_outer ray L .15068741(.001),.15149154(.01),.15423935(.1),.08844823(.5),.002224811(1); H×H.150591726. Second K=(1,1,1,2,3,3) pK L.01745854,Rfull2.17633124; mixtures H×H t.1 .174166/.256053,t.5 .131528/1.136133 positive. 780 P3×P3 products all positive; lowest L.03989162 uniform×uniform; H×H.15059173. General nonproduct P6 C_full untested. |
| AI6 | w4 theory/P3 extremes | VERIFIED | P3 extremes H.002224737,p1⊗p2.463269207,p1³.607570697,uniform3.856718410,H×H.150591726; dangerous directions H,p_outer,pattern(0,1,2,3),H×H all known L>0; no counterexample. |
| AI7 | w5 re-audit | PASS with artifact notes | pass true,audit_complete true; discrepancies invalid negative-mass SLSQP artifacts excluded (reported min−7.09e31; H_eps p_min−1.12e−13 numerical zero); w4 p1xp2 support note resolved105; base verified;w2 8 orbits min.002224811229 above H baseline;w3 no negative;w4 consistent; numeric only no exact cert. |
| AI8 | **No Q<0/R_full≤0/below baseline** | VERIFIED numerically | Across P3 vertices/mixtures/rays/valid SLSQP, P6 8 hyperplane orbits/products/rays/second-K, no negative and no point below H/H×H; best Q H .002224737 (w4 C0*)/H-p_outer tie .002224761(w3); best R_full H×H .162502422. |
| AI9 | Global proof/certificate | OPEN | No Q≥0/R_full≥0 proof; Phase21 degree3 full586 Handelman LP numerically infeasible; no SOS/SDP certificate; no global lower bound c n. |
| AI10 | Search coverage | NONEXHAUSTIVE | No exhaustive minimum-support/vertex enumeration; valid vertices mostly support124–125,H49 not proven minimal; no exhaustive all-face global optimization; general nonproduct P6 mixtures C_full gap; numeric only/local optima. |
| AI11 | Artifacts/notes | VERIFIED | Invalid SLSQP diverged points with negative mass/huge negative L excluded; w4 p1xp2 support note resolved105. |
| AI12 | No Θ claim | VERIFIED | corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only Θ claim. |

## One-line Phase-22 outcome
Broader search negative: best Q H .002224737 (w4 C0*)/H-p_outer tie
.002224761 (w3), best R_full H×H .162502422; 8 P6 hyperplane orbits all
positive min p_outer .002224811 others≥.01746; 134 P3 vertices/H rays/valid
SLSQP/780 products/second-K mixtures positive; no Q<0/R_full≤0; numeric only,
nonexhaustive; global proof open; corridor unchanged.
