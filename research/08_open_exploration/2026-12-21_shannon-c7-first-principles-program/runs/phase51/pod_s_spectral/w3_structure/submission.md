# W3 Phase-51 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-222, tree-6be26c8968d658d3). **Scope:** only `runs/phase51/pod_s_spectral/w3_structure/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. D141→n15 12+3 shear extension

K15(s)=[K12 rows | φ_i] plus [0^12|L], L=(1,2,3), D3∩L⊥={0,±v},v=(1,1,6), weight u³; D15 depends only effective s=v·φ∈K12*=F7^4 (2401 shears). Orthogonality D15(s)={(d12,0):d12∈D12∩K12⊥}∪{(d12,+v):f(d)=−s}∪{(d12,−v):f(d)=s}, f=d·K12 rows; |D12∩K12⊥|=141.

**Split s=0 (D141⊗H3):** D=**423**, Z=**4.349988393135**, Ea=4.576529395,target=2.694947025,Cfull=.065291306,Rfull=.033949362, **R2=.422840446770** (D141 .341589236+H .081251211), **Rphi=.721743971163** (D141 .569253308+H .152490663), RJ=.349594442. EC=[.533201219,.559679249,.595346567,.561310722,.862438010,.941838808,1,1,1,1,1,1,.587847183,1,1]. Ranks split K15=5,rankA12=4,rankB3=1 ⇒MI=0 product; nonzero s rankB3=2 ⇒MI=ln7.

**Sampled shears:** all24 single-axis neighbors δe_axis and120 random s∈F7^4:
- Every sampled shear has Rphi>split .721743971: neighbor min **.774837042** (s=[0,0,0,2]/[0,0,0,5],D459,R2.473897358); random min **.771842871** (s=[5,5,0,0],D429,R2=.378597394,RJ.303850814,Rfull−.033136448,Ea4.740511,target2.791510).
- Some shears lower R2 (s[5,5,0,0]: .422840→.378597) but raise Rphi (.721744→.771843); tradeoff. No sampled shear lowers Rphi; s=0 observed strict local min for Rphi, 145/2401 sampled (not exhaustive). Shears raise D to~600; no Rphi≤0/R2≤0.

## 2. n18 D141⊕K6 baselines; twist question

Rphi/R2/RJ/Rfull additive under products.
- D141⊗n6-Rphi-min (Rphi .296847404346,R2≈.047651994,Rfull.048171111079): n18 **Rphi=.866100712555**,R2≈.389241230,Rfull≈.000869262.
- D141⊗K* (Rphi .328194578473,R2 .030747107975,Rfull.048171111079): Rphi=.897447886682,R2=.372336343656.
Both >D141 .569253; per-level .8661/18=.0481167 >D141 .0474378; n15 split .721744/15=.0481163.

Can twists lower below D141? n15 sampled shears all raise Rphi; product baselines .866–.897; a twist would need ~.297 Rphi reduction, no mechanism/theorem. In principle non-product can lower vs products (n9/n12 D141), so not excluded; n18 15+3 has16807 effective shears, untested; block-triangular/general open for w1/w2/w4.

## 3. h/equality/lower bounds/Rphi≤0

D141 perm levels1–6 nondegenerate,7–12 deterministic; some forced-nonzero tail levels negative h (Phase50 h), offset by positive levels; actual Rphi .569253>0. n15 split adds H3 positive .152491; sampled shears still >.7217. **Rphi≥R2** always; D141 gap .227664; n15 split gap .298904 =D141 gap+.071239(H); products additive. Equality iff all conditional laws uniform on support C=1/m. No structural lower bound n15/n18 vs n12/n9 proved; Rphi≤0 needs average h≤0 with realizable weighted flow; D141 tail insufficient, no candidate. Per-level Rphi: n9 .0477425, D141 n12 .0474378 (slightly best), n15 split .0481163, n18 product .0481167; absolute Rphi best still n9 .429683 then n12 .569253. No all-n proof.

## 4. Search guidance w1/w2/w4

1. Exhaust all2401 n15 effective s for D141+L (sampled145 all raise Rphi; some lower R2); vary L8 hitting lines, D141 order/subblocks.
2. n18 15+3 shears (effective s∈K15*=F7^5,16807) or D141⊕K6 block-triangular twists; sample/optimize Rphi; target below D141 needs large non-product gain.
3. Optimize Rphi vs R2 separately: s[5,5,0,0] lowers R2 raises Rphi; for Rphi keep split s0 local, explore nonlocal s.
4. Other low-Rphi seeds D171 .587187,D149 .606525,n9bestRphi×L .582173 for n15/n18 twists/order optimization.
5. Rphi≤0 needs deterministic-concentrated h-negative flow with weighted closure (Phase49); no candidate; no all-n proof.

## Files

- `scripts/01_n15_probe.py` → `outputs/01_n15_probe.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Computed:** n15 split D423,Z4.349988393,R2.422840447,Rphi.721743971; split MI0→shear MIln7; all24 neighbors+120 random shears raise Rphi (min .7718/.7748>split), some lower R2 (s[5,5,0,0] .378597). n18 product baselines .866101/.897448. **Limits:** n15 145/2401 sampled; n18 twists untested; no Rphi≤0; Rphi≥R2/equality; no universal structural lower bound; no all-n proof. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
