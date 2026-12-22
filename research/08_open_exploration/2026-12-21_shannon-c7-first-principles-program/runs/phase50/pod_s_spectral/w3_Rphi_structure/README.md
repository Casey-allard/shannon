# Pod S / W3 Phase 50 — structure of the low-Rphi n12 D141 seed; why it wins and search guidance

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-219, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase50/pod_s_spectral/w3_Rphi_structure/` only |
| status | phase-50 complete; D141 reproduced (base order Rphi .573899143626, optimized order .569253308209,R2 .341589235681,D141,Z3.2418318035); fully entangled MI=3ln7; EC/Elog/Ephi/h structure; no Rphi≤0; no all-n proof |

## 0. D141 seed / order / metrics reproduced

K rows:
r0=(6,4,0,3,0,0,1,4,4,2,0,6), r1=(6,6,4,0,0,0,2,4,1,2,0,3), r2=(0,0,3,1,0,0,0,0,0,0,0,2), r3=(2,2,4,2,1,2,1,2,4,0,3,6).

Direct D12 enumeration: **D=141**, Z=**3.241831803464918**, weight hist `{0:1,3:4,4:2,5:6,6:10,7:14,8:32,9:32,10:22,11:14,12:4}`, E[a]=**3.8122814315963**, target=**2.2449099777067**, Cfull=**.11106850250168**, Rfull=**−.04730184933927**.

| order | R2 | Rphi | RJ | Rfull |
|---|---:|---:|---:|---:|
| identity base | .348599872351 | **.573899143626** | .272202479484 | −.047301849339 |
| perm [0,1,8,4,5,3,6,7,2,9,10,11] | .341589235681 | **.569253308209** | .268343230513 | −.047301849339 |

Order perm lowers Rphi by .004645835 and R2 by .007010637; D,target,E[a],Cfull,Rfull invariant. **D141 order-optimized Rphi=.569253308209 is the n12 record**, below prior n12 .573899 and product/shear values: n9bestRphi×L .582173, n9bestRphi pure s=0 .582173, tensorn6min² .593695; D171 minRphi .587187; D149 .606525. n9 best remains .429682791149. Per-level Rphi/n12=.569253/12=**.047437776** slightly below n9 .429682791/9=.047742532.

## 1. Structure / entanglement / effective base-shear-L

* rank K=4; rank first9 projection=**4** (=k, injective); rank last3 projection=**3** (full); kernel last3 projection dim1; kernel first9 projection dim0.
* MI(9|3)=(rankKA+rankKB−k)ln7=(4+3−4)ln7=**3ln7=5.837730447**. Maximal for this partition. D141 is **not** a 9+3 shear extension K9⊕L (which has first9 rank3, pure last3 line kernel, MI ln7/2ln7) and not a block/tensor product (MI0). It is a general non-block rank4 graph over its first9 subspace W4 (dim4) into all last3, no obvious base/shear/L decomposition; high entanglement correlates with lower Rphi.
* D141 is distinct from later D171 (rows first9 K9gap swapped +5e6+L) and D149 negative-R2 witness; D141 has full last3 rank3 and first9 injective.

## 2. EC/Elog/Ephi/h profile

Identity order:
* EC=[.533201219,.559679249,.595989478,1,.563522366,.870575466,.924794925,1,1,1,1,1] — only levels1–3,5–7 nondegenerate; levels4,8–12 deterministic.
* Elog=[.628856405,.583019527,.523584530,0,.579544869,.177844797,.100659721,0,0,0,0,0] (sum=2.593509423); Ephi=[.659568400,.633014391,.596559636,0,.640312782,.182600219,.106753694,0...] (sum=2.818809121); target=2.244909978; **R2=.348599872, Rphi=.573899144, Rphi−R2=.225299271**.
* Per-level gap Eφ−E(−lnC)=[.030711995,.049994864,.072975106,0,.060767913,.004755422,.006093972,0...]; sum=.225299271.
* Per-level h=Eφ−Epnz*ln(1/u1)=[.481944520,.467678798,.446547287,**−.150012349**,.473909191,**−.001560461**,**−.093012914**,−.228943355,−.227378138,−.259375307,−.185885778,−.150012349]; sum=Rphi=.573899. Deterministic levels with forced nonzero differences give negative h (levels4,8–12), offset by positive first3 and5. Thus Rphi>0 even with several negative-h levels; this is the Phase49 h view.

Perm order [0,1,8,4,5,3,6,7,2,9,10,11]:
* EC=[.533201219,.559679249,.595346567,.561310722,.862438010,.941838808,1,1,1,1,1,1]; only first6 nondegenerate, levels7–12 deterministic.
* Elog=[.628856405,.583019527,.524763481,.582599085,.190603723,.076656993,0,...] sum=2.586499213; Ephi=[.659568400,.633014391,.597223105,.642093696,.198131189,.084132506,0...] sum=2.814163286; target same; R2=.341589236,Rphi=.569253308; gap=.227664073.
* Perm reduces both Elog (−.007010) and Ephi (−.004646) sums while target fixed; Rphi lower. Identity and perm have same D/weights/target; only prefix order changes.

## 3. Why D141 wins Rphi; Rphi≤0/equality bounds

* D141 small D141 and only6–7 entropy-carrying levels; deterministic tail levels φ=0, so Ephi sum2.814 modest relative target2.245; Rphi−R2 gap.225–.228 < n9 gap.510. Target3.812 high (adjacent differences) while conditional collisions are relatively deterministic, reducing Ephi. Low Rphi is high target + small φ gap, not low R2 (R2=.342 vs n9 .00629).
* Rigorous Rphi≥R2 (φ(C)≥−lnC); D141 strictly positive gap .2253–.2277; equality iff every conditional distribution uniform on support C_i∈{1/m} a.s. D141 nonuniform C at nondegenerate levels, so strict.
* No structural lower bound relating n12 Rphi to n9 Rphi proven; per-level slight improvement .04744 vs .04774 observed; tensor additive bounds only products; non-product D141 beats n12 products.
* Rphi≤0 would require average h≤0 (Phase49): negative h deterministic-nonzero levels exist here but positive levels dominate; abstract deterministic cycles unweighted/non-realizable. Actual weighted h sum positive. No Rphi≤0 candidate; no all-n proof. Rphi≥0 not universal proven; Rphi≤0 would imply R2≤0.

## 4. Order sensitivity / local edges / candidate search

* Order identity→optimized perm lowers Rphi .004646/R2 .007011; 200 random permutations: best Rphi .593746>record .569253, min R2 .255109 (Rphi .679); record order is strongly optimized for both Rphi/R2 relative random sample, not exhaustive12!.
* Phase47 w4 local edits/permutations around D141 found none improving Rphi .569253308209; no R2≤0/Rphi≤0. D141 likely a local optimum in tested neighborhoods; global open.
* Candidate directions: general non-block rank4 planes with high first9 rank4/last3 rank3, high MI3ln7, small D141 and many deterministic levels; local edits/coordinate permutations; n9bestRphi seeds with order/shear; D171/D149 edits (but Rphi higher/order); tensor products give worse .582–.594; search realizable deterministic-nonzero tails/long h-negative runs but weighted closure required.
* Trade-off: D141 R2=.342 much higher than n9 .00629 and negative-R2 n12 witnesses; Rphi minimizes separately. R2≤Rphi still holds.

## 5. Files

* `scripts/01_d141_structure.py` → `outputs/01_d141_structure.json` — D141 direct D/metrics identity and perm order, EC/Elog/Ephi/gaps/h, hist, ranks/MI, 200 random order sample.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Reproduced:** D141 identity Rphi .573899143626,R2 .348599872; perm order Rphi .569253308209,R2 .341589235681; Rfull−.047301849339,D141,Z3.2418318035. **Structure:** rank first9=4=k,last3=3 ⇒ MI=3ln7 maximal, non-block/non-shear/non-product; only6–7 nondegenerate levels; negative-h deterministic tail levels but positive weighted sum; gap.225–.228. **Limits:** no Rphi≤0, no all-n lower bound, Rphi positivity finite-n; order/edits local only. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
