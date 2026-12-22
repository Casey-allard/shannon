# W3 Phase-50 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-219, tree-6be26c8968d658d3). **Scope:** only `runs/phase50/pod_s_spectral/w3_Rphi_structure/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. D141 reproduced; order effect

K rows [[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]. Direct D12: **D141,Z3.241831803464918**, hist `{0:1,3:4,4:2,5:6,6:10,7:14,8:32,9:32,10:22,11:14,12:4}`, E[a]=3.8122814315963,target=2.2449099777067,Cfull=.11106850250168,Rfull=−.04730184933927.

| order | R2 | Rphi | RJ | Rfull |
|---|---:|---:|---:|---:|
| identity | .348599872351 | **.573899143626** | .272202479484 | −.047301849339 |
| perm [0,1,8,4,5,3,6,7,2,9,10,11] | .341589235681 | **.569253308209** | .268343230513 | −.047301849339 |

Perm lowers Rphi .004645835 and R2 .007010637; D,target,Ea,Cfull,Rfull invariant. **.569253308209 n12 Rphi record**, below n9bestRphi×L/n9bestRphi pure .582173, tensorn6min² .593695, D171 .587187, D149 .606525; n9 best .429682791149. Per-level Rphi/n12=.047437776 slightly below n9 .047742532.

## 2. Structure / MI

rankK4; rank first9=**4** (=k injective); rank last3=**3** full; kernel last3 dim1, first9 dim0. **MI(9|3)=(4+3−4)ln7=3ln7=5.837730447** maximal. D141 is NOT 9+3 shear extension (which has first9 rank3, pure last3 line kernel, MI ln7/2ln7) and not product (MI0); it is a general non-block rank4 graph over its 4D first9 subspace into all last3, no obvious base/shear/L. High entanglement correlates with lower Rphi.

## 3. EC/Elog/Ephi/h profile

Identity: EC=[.533201219,.559679249,.595989478,1,.563522366,.870575466,.924794925,1,1,1,1,1] (only levels1–3,5–7 nondegenerate; 4,8–12 deterministic).
Elog=[.628856405,.583019527,.523584530,0,.579544869,.177844797,.100659721,0...] sum2.593509423; Ephi=[.659568400,.633014391,.596559636,0,.640312782,.182600219,.106753694,0...] sum2.818809121; target2.244909978; R2=.348599872,Rphi=.573899144,gap=.225299271.
Per-level Eφ−Elog=[.030711995,.049994864,.072975106,0,.060767913,.004755422,.006093972,0...].
Per-level h=Eφ−Epnz*L=[.481944520,.467678798,.446547287,**−.150012349**,.473909191,**−.001560461**,**−.093012914**,−.228943355,−.227378138,−.259375307,−.185885778,−.150012349]; sum=Rphi. Deterministic forced-nonzero tail levels4,8–12 have negative h, offset by positive levels1–3,5; actual sum positive.

Perm: EC=[.533201219,.559679249,.595346567,.561310722,.862438010,.941838808,1,1,1,1,1,1]; Elog=[.628856405,.583019527,.524763481,.582599085,.190603723,.076656993,0...] sum2.586499213; Ephi=[.659568400,.633014391,.597223105,.642093696,.198131189,.084132506,0...] sum2.814163286; R2=.341589236,Rphi=.569253308,gap=.227664073. Perm lowers both Elog and Ephi sums with target fixed.

## 4. Why D141 wins / bounds / Rphi≤0

Small D141 and only6–7 entropy-carrying levels; deterministic tail φ=0 so Ephi sum2.814 modest vs target2.245; gap .225–.228 < n9 .510. Target3.812 high while conditionals relatively deterministic → low Rphi. This is high target + small φ gap, not low R2 (R2=.342 vs n9 .00629).

Rigorous Rphi≥R2; D141 strict positive gap; equality iff all conditional laws uniform on support C=1/m. No structural lower bound n12 vs n9 proven; slight per-level improvement observed; non-product D141 beats products. Rphi≤0 needs average h≤0; negative h deterministic tail exists but positive levels dominate; abstract deterministic cycles unweighted/non-realizable (Phase49). No Rphi≤0; Rphi≤0 would imply R2≤0. No all-n proof.

## 5. Order/local edges/search

Identity→perm lowers Rphi .004646/R2 .007011. 200 random permutations: best Rphi .593746>.569253, min R2 .255109 at Rphi.679; record order strongly optimized relative random sample, not exhaustive12!. Phase47 w4 edits/permutations around D141 found none improving .569253; no R2≤0/Rphi≤0; global open.

Candidate search: general non-block rank4 planes with first9 rank4/last3 rank3, MI3ln7, small D and many deterministic levels; edits/permutations; n9bestRphi seeds; D171/D149 variants (higher Rphi); tensor products worse .582–.594. Trade-off: D141 R2 .342 vs n9 .00629/negative-R2 witnesses; Rphi minimized separately; R2≤Rphi holds.

## Files

- `scripts/01_d141_structure.py` → `outputs/01_d141_structure.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Reproduced D141** identity/perm values, D/Z/hist, EC/Elog/Ephi/h, ranks/MI=3ln7. **Structure:** general non-block/non-shear/non-product fully entangled plane; 6–7 nondegenerate levels; negative-h deterministic tail but positive weighted Rphi; gap .225–.228. **Limits:** no Rphi≤0, no all-n lower bound; local/order search nonexhaustive; Rphi positivity finite-n. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
