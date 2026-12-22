# LEDGER (Phase 40) — Pod E, task-188

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-40 results | Status |
| :--- | :--- | :--- | :--- |
| G1 | **verify seed G** | G=[I7|C14] rank7,0 uncovered/78124 bad systematic (all823542 hit);D9533,Ea8.334282935661,target4.907747566648,Cfull.018688330383,R2 1.082317860029,Rphi1.594580738673,RJ.786685063193,Rfull−.927891573025,H−L2.058242447593;w2/w3/w4/w5 verify | **verified** |
| L1 | **w2 local search** | 12 planes: seed+8 of94 hitting single-entry edits(196 attempted)+2 colperms+1 of40 generator replacements hitting;D9277–9567;per eval~1–1.6s. Best colperm_0 D9533,R2.917220074911179,Rphi1.5648695686282537 (improves seed R2 .1651,Rphi.0297). Still far above n21 direct minima .050201623218/1.011856245252 and n9 .006290758767/.429682791149; no≤0/below;coverage12 only;no full SA/tabu/multi-entry/restart;no cert. docs present | **small local improvement only** |
| L2 | **w4 partial** | 9 random multi-entry C14 edit trials,3 hitting+original evaluated; no R2 drop(min original1.082317860029);best Rphi edit_t9=1.584913430889 tiny improvement vs1.594580738673;far above;no≤0;SA/tabu/perms/shears/generator not completed;coverage9/4;docs present | **partial small Rphi gain** |
| T1 | **w3 systematic theory** | bad universe D^7\{0},D={0,±1,±2},5^7−1=78124;I covers745418/823542;hitting iff14 C cols cover all78124;verified0. Multiplicity hist{1:1678,2:7528,3:15696,4:19488,5:16700,6:10030,7:4658,8:1662,9:542,10:124,11:16,12:2};min1,max12,mean4.32228⇒1678 vectors covered exactly once→fragile. Per-col bad coverage list. Why high R2:D9533 vs random~12700/direct3993–4563;RJ positive no negative-Jensen;low-R2 n9 relies shared line/deterministic tails/small D39/negative RJ;generic dense C no structured tails;lowering needs structured tails/smaller D/reduce positive RJ;no obstruction proof. MITM dim14 split10+11,D9533. docs present | **proved/empirical** |
| M1 | **Missing** | full SA/tabu/multi-entry/restart/shear/perm sweep; only12 w2 planes+4 w4 evals; w1 NO README/submission/output at final; no drop toward n9/≤0; no proof local/global optimum; no all-n proof; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound | **open/incomplete** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ | **conditional** |
| A1 | **Audit w5** | report PASS2/2 exists (general_G.rank_hitting_Dtrie; audit.phase40_inventory); docs pending; independently verifies G rank/hitting/D-trie,w2 best colperm,Rphi .917220/1.564870,w4 partial9 trials; w1 delivered reverse-perm R2 .9805108967167833/Rphi1.3993805454649122,column replacement .9862702543/1.516432822,single edit1.028401199/1.559230135; coverage26 perms/588 edits/256 tries; all docs present | **audit PASS2/2** |

## Verdict

- **Verified general G; local search gives small improvements only: best R2 `.917220074911179`/Rphi `1.5648695686282537` at w2 colperm_0 (from1.082317860029/1.594580738673); still far above n21 direct .050201623218/1.011856245252 and n9 .006290758767/.429682791149. No drop toward n9 or ≤0; coverage very limited (12+4 planes; no SA/tabu/shears/full perms); w1 missing/no proof local/global optimum; no all-n proof; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound; corridor unchanged; EOH out of scope.**
