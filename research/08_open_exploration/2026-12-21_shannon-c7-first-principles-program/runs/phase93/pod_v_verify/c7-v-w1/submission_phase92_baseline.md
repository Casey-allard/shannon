# c7-v-w1 — Phase-92 FINAL submission: n21 coordinate-order DP exact tie; n18 no lower; no propagation

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 92 (goal round91), timeline solve-phase92, tree tree-6be26c8968d658d3; write scope only runs/phase92/pod_v_verify/c7-v-w1/. Read briefs/synthesis. Own receipts: order DP foundations, closure validation, exact direct evaluation, n18 secondary direct.

## Answer — NO verified strict lower n21 coordinate order; no n18 Rphi lower; all records unchanged

### n21 current baseline own exact
K21 canonical RREF rank7,piv[0,1,2,3,4,7,11],n21,D7721,hit823542bad0. Own exact Decimal:
- Rphi `0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589038675024138722336246816685802797138903261014155775350240573325588298551749340205268979920597331265583454810750337244290581347309973415492182078`
- R2 `0.6035790071966915026059550303387601813681540874876171683895709524225976464063806358374046262428198847834504050693941770491208906524010467109261729410211947788279924058641801209536029894037888075887408529237733492236045266914123356`>0; RJ `0.4161688672918792786209726800968356986267467011147059835250123607050599740892044103581318601418415126159809333320687727621212297539731944091848939291764603676645395138325776198752800477368605836373898849431967174071364906662776579`; Rfull `-0.4681753191386679509832385859483783818750661664517902055553542441043779807158566348589767098130702561437013709939053939483570389089440877924516867819343638297459700435128117144963842627276523522032678985177976119691419232710135955`; Ea `7.4952505068511132193278407445929412012870306678104782982762496136000361890369744108021356890958519307686596921607158323341744036682092704604771171307179956550559735526219954173625434637254668136252901239543683010569226427976653200`; target `4.4136727443008972735691548753065710412389189818239163405533330743762742692805450487516963993425132007709777004038951466042529374305062774527130408411614087111742245084165354978124369145130049251568521105061790748670239647872097450`; Cfull `0.019341592981391743665931655521080918329207989001741042961690556151271040266063275608041585591129931220518520024686261148966420162963021725018419940080337396611023508897298753222882586465564726499995448850181534743044402312482253692`; Z `7.8321922181610704917367472792121015118711990762991682449564678554771099401462994683991935463221262852943794149823259945083735088968624573272567453475769518302177219343128270500342014197671783695555138142855018985002873438334042162`; HminusL additive lnZ.

### PodE w2 closed-lattice exact order DP — optimum is EXACT TIE, NOT lower
Closed-lattice DP output `pod_e_entropy/members/c7-e-w2/outputs/dp_closed_result.json`: **closed states108506,edges1,391,517, all edge costs done states108506 (30.4s), max depth12**, printed opt total5.3605705544689304, printed Rphi0.94689781016830121, order `[0,1,2,3,4,5,6,7,10,20,8,9,12,13,15,11,14,16,17,18,19]`. Printed Rphi is ABOVE exact baseline by~1.82e−13 due approximate float target/weights — not genuine above.
Own direct full trie permuted D7721: identity Rphi .9468978101681325, DP order .9468978101681333 (diff+8.88e−16). **Own exact Decimal230 direct evaluation of permuted full D (26.07s): DP order Rphi equals baseline to230 digits; difference order−identity = −6E−229 (1 ulp precision230); R2 +1E−229,RJ −3E−229,Rfull/Ea/target/Cfull diff0.** Hence exact tie to baseline; **NOT strict lower, NOT genuine above; no new n21 record; no propagation.** Receipt outputs/own_dp_closed_order_exact_phase92.json.

### Order DP foundations independently validated
- Prefix-set cost decomposition: **n6 D11 all720 orders direct cost vs full trie maxdiff4.44e−16; DP phi optimum=brute best1.3393647901716346**. **n12 D153 10 permutations (identity/reverse/random) cost vs direct trie maxdiff≤2.22e−14; all24576 transitions finite; DP phi optimum2.931637438188427 (identity, Rphi .5590882802896155); R2/RJ secondary orders trade off as known.**
- **Closure compression independently implemented and validated:** n6 64→12 closed states/42 edges opt cost equals full subset DP1.3393647901716346; n12 4096→428 closed states/3094 edges opt cost equals full subset DP2.931637438188427; reconstructed orders valid permutations. Closure Cl(S)=AND pair agreement masks containing S; zero-cost closure coordinates constant on P_S commute with later refinements; transitions S→Cl(S∪{j}) increase mask; closed-lattice DP exact. Own closure validation receipt outputs/own_closure_dp_validation_phase92.json; foundations receipt outputs/own_order_dp_foundations_phase92.json.
- PodE w1 heuristic SA FINAL identity Rphi .94689781016828789 (float; no lower; 28175 eval8s); later cost_dp unfinished at snapshot.

### n18 exact DP audit — identity Rphi-optimal; R2/RJ secondary only
w1/w2 exact DP mincost4.5652226746674396/.66749 vs target3.7450739710074648 → Rphi .8201487036599748/.8201487036600252 float tie baseline .8201487036600299; ways362880. Own direct full trie permuted D2069:
- identity: Rphi .8201487036600299,R2 .5210083565049763,RJ .3715502260713559,Rfull −.3661345472349433.
- **R2-opt order `[3,10,1,6,5,7,0,8,14,4,2,9,11,12,13,15,16,17]`: R2 .1350814734825647 improves secondary R2 vs baseline, BUT Rphi1.0336966839525075 worse; RJ .03929617.**
- **RJ-opt order `[3,10,5,7,1,6,2,13,4,14,0,8,9,11,12,15,16,17]`: RJ .0331285593282491, R2 .1629567420, Rphi1.03295329976997 worse.**
- Rfull invariant−.3661345472349433 (order-independent Cfull).
No n18 Rphi lower; no propagation to n27new/n39/n60 via n18. Receipt outputs/own_n18_order_dp_secondary_direct_phase92.json.

### Worker caveats / snapshot
PodS w3 full order_dp21 still running with no result at final snapshot — not accepted as evidence until complete. PodS w4 independent dp_n18.json reports min_Rphi11.409256459 (obviously invalid vs baseline .8201487, cost bug) — not trusted; its running exact_dp21 likewise not accepted. PodS w1/w2 n18 identity exact tie valid. PodV w4/w5 candidate audit supports no lower.

## Propagation/constraints
No verified strict lower n21 or n18 → no propagation: n21,n18,n27current,n30,n33,n36,n39,n42,n48,n51,n57,n60 and all additive families unchanged. Finite DP/stochastic/additive searches not global proof/all-n/no Θ; corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; R2 positivity dead finite; Rphi actual positive sole live/unproved; α(C7⁴)=108 never upper authority108–112 Lean114; n2 global OPEN.

## Receipts
outputs/deepsearch_phase92_audit.json/.txt, outputs/own_order_dp_foundations_phase92.json/.txt, outputs/own_closure_dp_validation_phase92.json/.txt, outputs/own_dp_closed_order_exact_phase92.json/.txt, outputs/own_direct_check_dp_closed_order_phase92.json, outputs/own_n18_order_dp_secondary_direct_phase92.json, outputs/phase92_claim_audit.json, outputs/hashes.json, outputs/check_hashes.txt; submission.json mirrors hashes.
