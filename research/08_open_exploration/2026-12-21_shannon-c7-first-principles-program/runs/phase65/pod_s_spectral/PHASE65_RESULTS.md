# Pod S — PHASE 65 RESULTS (task-255, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase65/pod_s_spectral/`. **Status:** Phase-65 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** independent n15 global anneal/evolution and order/edits from n12⊕line;
seek lower/counterexample.

# HEADLINE: NO genuine Rphi below n15 n12new⊕L3 record .7115789432432673 and
# NO Rphi≤0 found in Phase65. Record holds against independent w4 MITM evolution
# (594 evals), w2 deep order edits/shears (3151 order evals,450 single edits),
# w1 partial anneal. Still above n12 .559088 and n9 .429682791149; no lower/
# counterexample. No new record; baseline remains best.

**Baseline K15 identity rows over F7:**
```
[[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],
 [0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
```
**rank5; hitting all16806 nonzero bad0; D459**,Z4.349988393135243. **Rphi
.7115789432432673 (w4 .7115789432432718; w2 .7115789432392696; w1
.7115789432432709; differences 4e−12–4e−15 rounding),R2 .41531757806761815,
RJ .33304577854127304,Rfull−.0631534692015503,Ea4.793284846562089,target
2.8225862049045243,Cfull.06332768170534316.** EC identity
[.541818704,.556821183,.592125826,.550606318,.780160965,.974934587,1,
.968896465,1,1,1,1,.587847183,1,1]. Beats old n15 .7217439711627707 by
.010165027919; still above n9 .429682791149/n12 .559088; Rphi positive,no≤0.
w3 structure: rank5,rankA12=4,rankB3=1,hitting16806 bad0,zero columns0,column
nonzero counts[1,1,1,1,1,2,3,2,3,1,1,1,1,1,1],b* margin .610739894345405,Iq
15.166342108796,ratio21.313647; old n15 D423,Rphi.721743971,R2.422840447,RJ
.349594442,Rfull.033949362; new−old Rphi−.0101650279195,R2−.007522868702. w3 docs
present.

---

## 1. w4 independent n15 evolution/order (complete; docs present)
Own MITM evaluator split7+8 F7⁵ syndrome matching, own hitting checker all16806
nonzero,RREF. Baseline validated D459,rank5,bad0,Rphi.7115789432432718
(+4.4e−15),R2.41531757806762615,RJ.3330457785413019,Rfull−.0631534692015503,
E4.793284846562089,target2.8225862049045243,Cfull.06332768170534314. Evolution6
seeds×2 restarts×90 mutations=**594 evals,594 valid hitting,583 unique subspace/
order states,wall20.2s.** Mutations single/two-entry,column swaps,sign flips,row
replacement,crossover; only rank5+hitting accepted. **No Rphi below baseline
.7115789432432673:** best baseline itself (+4.4e−15 roundoff); no Rphi≤0.
Best R2 in run .09453427537395331 at D171⊕L3,D513,rank5,bad0,Rphi.790749485349
(not new low). No counterexample. Docs present.

## 2. w2 deep n15 order/edits/shears (complete; docs present)
Baseline w2 evaluator Rphi.7115789432392696,R2.41531757806762526,RJ
.333045778541301,Rfull−.0631534692015503,Ea4.793284846562089,target
2.8225862049045243,Cfull.06332768170534316; rank5,hitting16806 bad0,D459.
- **Order search3151 unique evals10.1s:**10 block-preserving random interleavings
  maxΔRphi1.33e−15,ΔR2 4.44e−16 (invariant); exhaustive105 single swaps best
  Rphi identity; best single-swap R2 .2156746615458096;600 random permutations+
  2500-swap annealing best Rphi stays identity/identity. **Best R2 order
  .21566451837609613 at perm[1,0,9,3,4,6,12,8,13,11,2,10,7,14,5],Rphi
  .7773707223588455 (tradeoff,not Rphi); bestRJ .1561256212262947 perm
  [0,9,2,3,4,5,6,7,8,1,10,11,12,13,14],Rphi.8025127445505214.** No order lower.
- **All450 single-entry edits:450 rank5,270 hitting evaluated2.6s; best Rphi
  .7115789432392696 tied baseline (edits[0,4,5],[0,5,5],[1,1,6],[1,11,3],
  [2,2,6] etc tie≤1e−15); no improvement.** 60 random two-entry edits:58 rank5,
  22 hitting,best tie baseline edits[[0,1,0],[2,1,0]];next best .721084,.721143
  worse. 40 random row replacements:2 hitting,bestRphi.7661173781824995,D587,R2
  .48285202759886126 worse. No edit improved baseline→no post-edit order needed.
- **Shears:** lower-left row5=(t|L3),3 random t∈F7^12 hitting True/0bad,rank5,
  D589,Rphi.782889848211,.767756904625,.777701159364,R2.48–.50 all worse; D
  changes with t; not exhaustive F7^12. Upper shears `(K12 rows|s_i e1)` all2401
  scanned Phase63 best split s=0 .7115789432392696; general Φ∈F7^{4×3} reduces
  to effective c=Φv∈F7^4 already covered by those2401; not rerun. Row/GL4 ops
  preserve rowspace; column perms covered by orders; sign flips invariant.
Total13.1s. **No lower/no Rphi≤0.** Docs/output present.

## 3. w3 n15 structure/theory (complete; docs present)
D459,Z4.349988393135243,hist{0:1,3:4,4:4,5:8,6:12,7:28,8:46,9:48,10:72,11:74,
12:66,13:64,14:28,15:4};EC as baseline;rank5,rankA12=4,rankB3=1,hitting16806
bad0,zero columns0,column nonzero counts[1,1,1,1,1,2,3,2,3,1,1,1,1,1,1];
b* margin .610739894345405;Iq15.166342108796,ratio21.313647. Compare old n15
D423,Rphi.7217439711627707,R2.42284044676981836,RJ.3495944416017709,Rfull
.033949361749381346;new−old Rphi−.0101650279195038,R2−.007522868702199315.
Product additivity; **only interleavings preserving relative order inside each
factor are invariant** (w3 correction: arbitrary full15 perms reorder n12 factor
and are NOT symmetries; w3 20 random full perms Rphi.756958–1.047917 all worse;
min random R2 .409057 tradeoff; Phase63 over-broad "any order" claim corrected).
Only nonproduct shears/twists can lower sum; n15 product improves old record by propagation of n12 factor improvement;
still above n12/n9;Rphi positive/no≤0. docs present.

## 4. w1 anneal continuation (incomplete states; docs now present)
State proposals13258,valid_evaluated235,unique_valid238 (inconsistency likely
accepted-rank count),seconds29.7,complete? false;best K15 baseline product,
D459,Rphi.7115789432432709,R2.41531757806762526,RJ.3330457785413059,Rfull
−.0631534692015494,Ea4.793284846562088,target2.8225862049045234,Cfull
.06332768170534314,hit_bad0,Z4.349988393135243;archive_top50 baseline then old
n12 product .7175072060060979 (worse). No final README/submission/complete
archive at wrap;no lower;fallback docs;not used for headline.

## 5. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true**: baseline verified;
w4/w2 sub-record differences rounding noise (w4 +4.4e−15; w2 .7115789432392696
~4e−12 lower in print but same identity/baseline within float; not genuine);
no Rphi<.7115789432432673/no Rphi≤0; w1 pending flagged; w3 structure
qualitative; semi-audit only no full independent recompute all candidates.
w2/w3/w4 docs present;w1 docs present after wrap with three incomplete states (a/b/c) all best baseline rounding/no lower. **Open:** n15 record .7115789432432673
holds;no genuine lower/no Rphi≤0;still above n12 .559088/n9 .429682791149;
global minimum not proven;w1 anneal incomplete/no archive;w2 lower-left shears
only3 random t (not exhaustive F7^12),two-entry/row sampled;w4 evolution594
evals not exhaustive;general nonproduct n15 twists untested beyond sparse shears;
Rphi positivity/all-n proof absent;float64 only;no exact/interval cert;no finite-
only Θ claim;corridor unchanged.

## 6. Files
`PHASE65_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n15_anneal/` (partial fallback),
`w2_n15_orders_edits/`, `w3_n15_theory/`, `w4_independent_n15/`,
`w5_phase65_audit/`.
