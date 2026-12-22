# Pod S / W3 Phase 51 — D141 shear/twist extensions to n15/n18, block structure and Rphi search guidance

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-222, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase51/pod_s_spectral/w3_structure/` only |
| status | phase-51 complete; D141→n15 12+3 shear family analyzed (effective s∈F7^4); split D423,R2 .422840447,Rphi .721743971; sampled24 neighbors+120 random shears none lowers Rphi (all≥.7718/.7748); n18 additive baselines; no all-n proof |

## 0. D141 ordered seed / structure (Phase50)

Ordered K12 rows [[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]]. D=141,Z=3.241831803465,R2=.341589235681,Rphi=**.569253308209**,RJ=.268343230513,Rfull=−.047301849339,Ea=3.812281431596,target=2.244909977707. rank first9=4, rank last3=3, k=4 ⇒ MI(9|3)=**3ln7** (non-block/non-shear/non-product). Perm-order EC first6 nondegenerate; levels7–12 deterministic; gap Rphi−R2=.227664073.

## 1. D141 → n15 12+3 shear extension

K15(s) rows = [K12 rows | φ_i] (i=1..4) plus [0^12 | L=(1,2,3)]. Hitting is automatic for all φ since K12 hitting and L line hitting (first nonzero block argument); D15 depends on effective s=v·φ∈K12*=F7^4, v=(1,1,6) (D3∩L⊥={0,±v}, weight u³), **2401 effective shears**. Orthogonality:
D15(s)={(d12,0):d12∈D12∩K12⊥} ∪ {(d12,+v):f(d12)=−s} ∪ {(d12,−v):f(d12)=s}, with f(d)=(d·r0,d·r1,d·r2,d·r3)∈F7^4.
D12 group counts: |D12∩K12⊥|=141=N(f=0); total groups2401 (over all D12=3^12 differences).

**Split s=0 (product D141⊗H3):** D=141+2·141=**423**, Z=**4.349988393135242**=Z_D141·Z_H, Ea=4.576529394708,target=2.694947024712,Cfull=.065291306291,Rfull=.033949361749, **R2=.422840446770** (D141 .341589235681+H .081251211089), **Rphi=.721743971163** (D141 .569253308209+H .152490662954), RJ=.349594441602. EC=[D141 perm EC first6; levels7–12=1; H3 [.587847183,1,1]]:
[.533201219,.559679249,.595346567,.561310722,.862438010,.941838808,1,1,1,1,1,1,.587847183,1,1].
Ranks: K15 split rank5, rank first12=4, rank last3=1 ⇒ **MI=0** (product). Nonzero s: rank last3=2 ⇒ **MI=ln7**.

**Shear sampling:** all24 single-axis neighbors s=δ e_axis (δ=1..6) and120 random s∈F7^4:
* **Every sampled shear has Rphi>split .721743971**: neighbor min Rphi=**.774837042** (s=[0,0,0,2] or[0,0,0,5],D459,R2.473897358); random min Rphi=**.771842871** (s=[5,5,0,0],D429,R2=.378597394,RJ=.303850814,Rfull=−.033136448,Ea4.740511,target2.791510).
* Some shears lower **R2** (e.g. s=[5,5,0,0]: R2 .422840→.378597) but raise Rphi .721744→.771843; R1/Rphi tradeoff. No sampled shear lowers Rphi below split; s=0 is observed strict local min for Rphi in this family, but not exhaustive2401 (145/2401 sampled).
* Shears raise D from423 up to~600; entropy/target change; random top values >split; no n15 Rphi≤0/R2≤0.

## 2. n18 D141⊕K6 / twisted baselines

Rphi/R2/RJ/Rfull additive under tensor product. Direct D141⊗K6:
* with n6 **Rphi-min** plane (Rphi=.296847404346 at orbit1/order; R2≈.047651994): n18 Rphi=**.569253308209+.296847404346=.866100712555**; R2≈.341589235681+.047651994≈.389241230; Rfull≈−.047301849339+.048171111079=+.0008692617.
* with n6 K* min-R2 canonical plane (Rphi .328194578473,R2 .030747107975,Rfull .048171111079): n18 Rphi=.897447886682,R2=.372336343656.
Both Rphi products >D141 .569253; product Rphi per level .8661/18=.0481167 >D141 .0474378; n15 split .721744/15=.0481163 >D141.

**Can twists lower below D141 .569253?** n15 shears sampled all raise Rphi above its split .7217; product n18 baselines .866–.897; a non-product twist would need to remove ~.297 from n18 product to go below D141, with no mechanism/theorem; possible in principle (n9 shear lowered Rphi vs split .516→.483; n12 non-product D141 beats products), but no evidence; not excluded by any lower bound. Twisted n15+3 extension has effective s∈K15* dim5 →7^5=16807 shears; not sampled here. General block-triangular twists/other bases open for w1/w2/w4.

## 3. Per-level h, equality/lower bounds, Rphi≤0

* D141 perm order: nondegenerate levels1–6; levels7–12 deterministic. Some deterministic forced-nonzero tail levels have negative h=Eφ−Epnz L (Phase50 h identity levels4,8–12 negative), but positive levels dominate weighted sum; actual Rphi=.569253>0. Split n15 appends H3 positive level13 .15249; still positive; shear shifts h but sampled sum >.72174.
* **Rphi≥R2** always (φ(C)≥−lnC); D141 gap .227664; split n15 gap=.721744−.422840=.298904 =D141 gap+.071239(H gap); n18 product gap additive. Equality Rphi=R2 iff every conditional law uniform on support (C_i∈{1/m}) a.s.; not satisfied by D141/H/nonuniform crystals.
* No structural lower bound relating n15/n18 Rphi to n12/n9 proved; Rphi≥0 not universal; Rphi≤0 would imply R2≤0. Rphi≤0 would require average h≤0, i.e. dominant deterministic-nonzero/concentrated rows with realizable weighted flow; D141 negative tail insufficient (offset), n15 shears sampled no negative. No Rphi≤0 candidate.
* Rphi/n per level: n9 .0477425; D141 n12 .0474378 (slightly better); n15 split .0481163; n18 product .0481167; Rphi best remains n9 .429682791149 absolute, n12 .569253308209. No all-n proof.

## 4. Search guidance for w1/w2/w4

1. **Exhaust all2401 n15 effective s** for D141+L (we sampled145; all raise Rphi, some lower R2). Metric depends only s∈F7^4; functional-group enumeration cheap. Also vary L among8 hitting lines and D141 order/sub-block.
2. n18 15+3 shears (effective s∈F7^5,7^5=16807) or D141⊕K6 block-triangular twists; sample/optimize Rphi; target belowD141 would require large non-product gain; none yet.
3. Optimize Rphi separately from R2: s=[5,5,0,0] lowers R2 but raises Rphi; for Rphi keep split s=0 local; explore nonlocal s.
4. Other low-Rphi seeds (D171 minRphi .587187, D149 .606525, n9bestRphi×L .582173) for n15/n18 twists; tune coordinate orders (D/Rfull/target invariant, Rphi order-dependent).
5. Rphi≤0 requires deterministic-concentrated h-negative flow; test long forced-nonzero runs but weighted closure/prefix probability mandatory (Phase49). No all-n proof; no finite-only Θ claim.

## 5. Files

* `scripts/01_n15_probe.py` → `outputs/01_n15_probe.json` — D141→n15 D15(s), split metrics/EC,24 neighbor+120 random shear measurements, ranks/MI, h/theory notes.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Computed:** n15 split D423,Z4.349988393,R2.422840447,Rphi.721743971; ranks split MI0→nonzero s MIln7; all24 neighbors and120 random shears have Rphi≥.7718/.7748>split .721744; some lower R2 (s[5,5,0,0] .378597) but raise Rphi. n18 product baselines .866101 (Rphi-min K6) / .897448 (K*). **Limits:** n15 sampled145/2401; n18 twists untested; no Rphi≤0; Rphi≥R2/equality; no structural universal lower bound; no all-n proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
