# Pod S / W3 Phase 52 — n18 15+3 shear extensions from D141/H3; why .8661007 is a sheared neighbor; Rphi bounds/search

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-225, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase52/pod_s_spectral/w3_structure/` only |
| status | phase-52 complete; n18 15+3 effective s∈F7^5; split s0 .874234634; **neighbor s=(0,0,0,0,2) exactly realizes D141⊕K6min .86610071255/R2 .51354402563,D1551**; 30 other sampled shears all worse; no gain toward D141 .569253; no all-n proof |

## 0. Baselines / extension setup

D141 n12: Rphi=**.569253308209**,R2=.341589235681,Rfull=−.047301849339,D141, per-level Rphi .047437776. n15 split D141⊗H3: Rphi=**.721743971163**,R2=.422840446770,D423,Rfull=.033949361749; per-level .048116265.

Build n18 from K15=D141⊗H3 (dim5 hitting) by 15+3 shear: K18(s)=rows [K15_i | φ_i] (i=1..5) plus [0^15 | L3=(1,2,3)]. Hitting automatic for every φ (first nonzero among first15 hits; else tL3 hits); effective \(s=v·φ∈K15^*=F7^5\), v=(1,1,6), D3∩L⊥={0,±v}, weightu³. **16807 effective shears**; D18(s) depends only s.

Orthogonality:
\[
D18(s)=\{(d_{15},0):d_{15}∈D15∩K15^\perp\}\cup\{(d_{15},+v):f(d_{15})=-s\}\cup\{(d_{15},-v):f(d_{15})=s\},
\]
where \(f(d_{15})=(d_{12}·K12\ \text{rows},\ L·d_3')∈F7^5\) for \(d_{15}=(d_{12},d_3')\), with d3' the last3 coordinates inside the first15. Factorization: d12∈D12all(531441) groups f4 (2401 groups; f4=0 size141); d3'∈D3all(27) groups f5=L·d3' (counts {0:3,1:4,2:4,3:4,4:4,5:4,6:4}). D15base=|f4=0|·|f5=0|=141·3=**423**.

Ranks/MI: split s=0 gives K18=D141⊗H3⊗H3; first12 rank4, last6 rank2,k6 ⇒ MI(12|6)=0; nonzero s gives first15 rank5, last3 rank2,k6 ⇒ MI(15|3)=**ln7**.

## 1. n18 sampled shears: .8661007 is a particular shear s=(0,0,0,0,2)

* **s=0 split D141⊗H3⊗H3:** D=**1269**, Z=5.836946568353, E[a]=5.340777357819,target=3.144984071718,Cfull=.038381310463,Rfull=.115200572838, **R2=.504091657858**, **Rphi=.874234634116**, RJ=.430845652690. (=D141+2×H3 additive; Rfull RfullD+2×.081251211=.115200573.)
* **Neighbor s=(0,0,0,0,2):** D=**1551**, **Rphi=.866100712550**, R2=**.513544025631**, RJ=.414234249963, Rfull=**.000869261739**. This exactly reproduces D141⊗K6min baseline (Rphi .866100712543,R2 .513544025631,D1551 additive): the 5th-coordinate shear turns H3⊗L into the n6 Rphi-min plane. **Previous n18 best .8661007 is itself a sheared neighbor, not split s0.**
* Other 14 single-axis neighbors (δ=1,2,3 across5 axes): Rphi **.89676302 to1.20318**, all worse (second best s=(0,0,0,0,3) .896763,R2 .520531; next .927328).
* 15 random s∈F7^5: Rphi range **1.023350–1.285257**, R2 .5663–.9222; D1471–2415; none below .8661007 or even below s0 .8742346. Min random s=[0,1,1,6,6],Rphi1.02335,R2.610019,Rfull−.299896.
* No sampled shear lowers Rphi below .86610071255; s=(0,0,0,0,2) is best among31 sampled shears; s0 split is worse by .008133922. Full16807 not scanned.

## 2. Can n18 shear beat .8661007 or D141 .569253?

* To beat **previous best .86610071255**, any reduction below it suffices (currently equal); sampled none. To beat split .8742346 needed only .008133922 (0.93%) and is achieved by the s5=2 shear → D141⊗K6min. Further modest reduction below .8661 would need a new non-product shear; possible in principle (n9 shear lowered Rphi .5164→.4838; D141 non-product lowered Rphi vs products .5937→.5693), but not observed in31 samples; full16807/local order search is candidate.
* To beat **D141 .569253308209 absolute**, need reduction **.296847404341** from .86610071255 (34.27%) or **.304981325907** from split .874234634 (34.89%). Per-level would need Rphi/n18<.0316252 vs current .0481167 (D141 n12 .0474378, n9 .0477425) — a ~34% per-level cut, far larger than any observed shear/non-product Rphi gain; no mechanism/theorem; very unlikely from local shears, not proven impossible.
* Product baselines: D141⊗K6min .86610071254,R2 .51354402563,D1551; D141⊗K6star .89744788686,R2 .37233634366; D141⊗H3⊗H3 .87423463412,R2 .50409165786; n9bestRphi×L3 .582173454 (n12). Per-level Rphi: n9 .0477425, D141 .0474378 (lowest), n15 split .0481163, n18 products .0481167, n18 s0 .0485686.

## 3. h / Rphi≥R2 / equality / Rphi≤0

* Rphi≥R2 always (φ(C)≥−lnC). n18 s0 gap=.874234634−.504091658=**.370142976** (=D141 gap .227664073+2×H gap .071239452); n18 s5=2 best gap=.866100713−.513544026=**.352556687** (=D141 gap+K6 gap .124892614). Equality Rphi=R2 iff every conditional law uniform on its support (C_i∈{1/m}) a.s.; D141/H/K6 nonuniform levels ⇒strict gap.
* Per-level h: D141 deterministic tail levels (Phase50 levels7–12 in perm order) include negative h forced-nonzero states, offset by positive levels; H3 adds positive; s5=2 product adds K6 positive levels; actual weighted Rphi positive. No Rphi≤0 candidate; Rphi≤0 would imply R2≤0; no all-n lower bound.
* Nonzero-s n18 shears have MI(15|3)=ln7; K18 s5=2 is product D141⊗K6 across12|6 (MI0 there) but as 15|3 extension has last3 rank2; entanglement not required for .8661.

## 4. Search guidance for w1/w2/w4

1. Scan/exhaust **16807 n18 effective s** for K15=D141⊗H3; known best s=(0,0,0,0,2); local neighborhoods in s around it, coordinate order optimization (Rphi order-dependent, D/target/Rfull invariant), local seed changes.
2. Vary K15: use n15 shears from D141+H3 (Phase51; sampled all raised Rphi, some lower R2) as base for n18: K15(s4) then append L3 with new s5; also K15 built from D171/D149/n9bestRphi; D141⊗K6min direct vs twist.
3. General n18 block-triangular / arbitrary rank6 hitting K/twists: D141⊗K6min, D141⊗K6star, D141⊗H3², n9bestRphi⊕...; explore non-product covers, coordinate permutations.
4. Keep Rphi and R2 objectives separate: s5=2 lowers Rphi vs s0 but raises R2 (.50409→.51354); Rfull changes .1152→.000869.
5. To test Rphi≤0: need average h≤0 (deterministic-concentrated rows) with realizable weighted flow; abundant deterministic tail but positive levels dominate; no candidate; all-n proof open.

## 5. Files

* `scripts/01_n18_probe.py` → `outputs/01_n18_probe.json` — D18(s) factorization, s0/neighbor/random metrics/D, ranks/MI note.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Computed:** n18 s0 split D1269,Rphi .874234634,R2 .504091658; neighbor s=[0,0,0,0,2] D1551,Rphi .866100713,R2 .513544026,Rfull .000869262, exactly D141⊗K6min; other14 neighbors .8968–1.203,worse;15 random1.023–1.285;31 sampled none below .8661007. **Gain needed:** to beat D141 .569253 requires .29685 (34.3%) Rphi reduction, far beyond observed; unlikely/local shears no evidence; no proof impossible. **Bounds:** Rphi≥R2, equality uniform conditionals; gaps .37014/.35256; no Rphi≤0; no all-n proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
