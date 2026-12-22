# c7-v-w3 — Phase-35 independent adversarial audit: NO Pod S Grassmannian search/new Rphi values; size envelope numeric positive .006288146333, type envelope exact but TAUTOLOGICAL not cert; w4 products positive; w3 finite-state no all-n bound; w5 pass with tautology caveat; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-175`.
**Write scope:** `runs/phase35/pod_v_verify/c7-v-w3/` only (phase0–34 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase35 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE35_RESULTS absent close—worker outputs only. Pod E not audited.

## Scope finding — NO Grassmannian search or new R_phi values from Pod S
Pod S phase35: w1 n9 support states,w2 support-size/type envelope,w3 finite-state theory,w4 product support types. NO RREF-neighbor/pivot/free-entry/generator/column-swap/shear hillclimb/tabu/anneal outputs,no best neighbor/path,no new R_phi values. No drop below .006290758767,no R2/Rphi≤0 counterexample reported/verified. Prior baseline R2 .006290758767,Rphi .516431574789/global n9 Rphi .429682791149 remain.

## w1 support states valid
D39,Z2.41597735261586,Ea2.801243955546,target1.649547815037,RJ−.020822570100,R2 .006290758767,gap .027113328867; known_check EC/mu/var/k3 match independent. Prefix nodes/level[1,3,7,11,23,23,39,39,39]. Totals contiguous_triple count9 mass3.8116541265,gap2_pair8 mass.3716900645,singleton156 mass4.2004120798,adjacent_pair12 mass.6162437292. Types s1,s2_d1,s2_d2,s3_{1,1,5}.

## w2 size/type envelopes
Size envelope sum .027110716433 vs actual gap .027113328867 residual2.6124336e−6; RJ+size .00628814633349>0 numerical only. Type envelope sum .027113328866836 matches actual gap residual3.3e−16; RJ+type .006290758767104=actual R2. **w5 final discrepancy:** within each (level,support-type) C constant (20 groups zero C variation) → type envelope tautological trivially recovers actual gap; NOT independent/distribution-free/all-n certificate; read w2 wording numerical identity only.

## w4 product table all positive with same caveats
n9 RJ+size .006288146333,RJ+type .006290758767; n18 n9best² .012576292667/.012581517534; n12 K*² .061494215950 both; n12 K*² order .043910864451; n15 n6best+n9best .028243578559/.028246190993; n15+line .109494789648/.109497402081. ALL positive. Type residual~1e−14 tautological; size residual2.612e−6 n9/n18/n15; n12 K*² residual2.8e−15; no R2/Rphi≤0.

## w3 finite-state theory valid negative
Prefix states [1,3,7,11,23,23,39,39,39]; four types; unique C/level [1,2,3,3,1,3,1,1,1]; state bounds crude exponential; KKT active strata exponential. Per-n finite only; no uniform finite automaton/state count across n; no all-n certificate; needs universal support-class mass/moment bounds unproved.

## w5 final pass with one discrepancy
verify pass TRUE,audit_complete TRUE; discrepancy w2 'type envelope numerically certifies R2 baseline/c0' must be read numerical identity only,not rigorous certificate—C constant within each (level,support-type),grouping by exact support trivially recovers actual gap; not distribution-free/all-n proof. w5 validates baseline trie/w1/w2/w3/w4 products within limits. Earlier early passfalse superseded.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p35_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p35_receipts.{json,out}, phase35_pods_poll.log.

**Bottom line:** No Pod S Grassmannian search/new Rphi outputs; only support-type/finite-state. w1 baseline states reproduce RJ−.02082257,R2.006290758767,D39,nodes[1,3,7,11,23,23,39,39,39],four types. Size envelope .027110716433 residual2.612e−6,RJ+size.006288146333>0 numerical; type envelope .027113328867 exact but tautological/not independent cert (C constant per type,20 groups zero variation). w4 products all positive same caveats. w3 finite-state per-n finite exponential,no uniform all-n cert. w5 pass true/complete true with tautology discrepancy. No R2/Rphi≤0; Pod S root/Pod L absent; no complete Θ(C7) proof; corridor unchanged.
