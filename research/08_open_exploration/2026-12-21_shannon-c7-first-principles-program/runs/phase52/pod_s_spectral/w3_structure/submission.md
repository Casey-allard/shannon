# W3 Phase-52 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-225, tree-6be26c8968d658d3). **Scope:** only `runs/phase52/pod_s_spectral/w3_structure/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. n18 15+3 extension from K15=D141⊗H3

K18(s)=[K15_i|φ_i] i1..5 plus [0^15|L3], L3=(1,2,3); hitting for all φ; D3∩L⊥={0,±v},v=(1,1,6),weightu³; effective **s∈K15*=F7^5,16807 shears**. D18(s)={(d15,0):d15∈D15∩K15⊥}∪{(d15,+v):f=−s}∪{(d15,−v):f=s}, f=(d12·K12 rows, L·d3')∈F7^5. D15base=141×3=423. f4 groups2401 (f4=0 size141); D3 L·d3' counts {0:3,1..6:4}. Split s0: D1269, rank first12=4,last6=2 ⇒MI12|6=0; nonzero s first15=5,last3=2,k6 ⇒MI15|3=ln7.

## 2. n18 shear result: best .8661007 is neighbor s=(0,0,0,0,2)

- **s=0 split D141⊗H3⊗H3:** D**1269**,Z5.836946568353,Ea5.340777357819,target3.144984071718,Cfull.038381310463,Rfull.115200572838, **R2=.504091657858**, **Rphi=.874234634116**,RJ.430845652690 (=D141+2H additive).
- **neighbor s=[0,0,0,0,2]:** D**1551**, **Rphi=.866100712550**,R2=**.513544025631**,RJ.414234249963,Rfull=**.000869261739**. This exactly reproduces D141⊗K6min baseline (.866100712543/R2 .513544025631/D1551): the 5th shear turns H3⊗L into n6 Rphi-min plane. **Previous n18 best is itself a sheared neighbor, not s0.**
- Other14 single-axis neighbors Rphi **.896763–1.20318** all worse (second s=[0,0,0,0,3] .896763,R2 .520531); 15 random s Rphi **1.023350–1.285257**,R2 .5663–.9222,D1471–2415; none below .8661007 or split .8742346. Min random s[0,1,1,6,6] Rphi1.02335,R2.610019.
- 31 shears sampled (s0+15 neighbors+15 random); none lowers below .86610071255; full16807 not scanned.

## 3. Gain needed / can beat D141 .569253?

- Beat previous n18 best .8661007: currently equal; any reduction suffices, none sampled. Beat split .8742346 needed only .008133922 (0.93%), achieved by s5=2 shear→D141⊗K6min. Modest further non-product reduction conceivable (n9 shear lowered Rphi .5164→.4838; D141 non-product .5937→.5693) but not observed.
- Beat D141 **.569253308209 absolute** from .86610071255 needs **.296847404341 (34.27%)** reduction (from split .874234634 needs .304981326,34.89%). Per-level would need <.031625 vs current .0481167; ~34% per-level cut, far beyond any observed shear/non-product gain; unlikely, no theorem impossible.
- Baselines: D141⊗K6min .86610071254/R2 .51354402563/D1551; D141⊗K6star .89744788686/R2 .37233634366; D141⊗H3² .87423463412/R2 .50409165786; n9bestRphi×L3 .582173454. Per-level Rphi n9 .0477425,D141 .0474378(lowest),n15 split .0481163,n18 products .0481167,n18 s0 .0485686.

## 4. Bounds/equality/Rphi≤0

Rphi≥R2 always. n18 s0 gap=.370142976 (=D141 gap .227664073+2×.071239452); s5=2 best gap=.352556687 (=D141 gap+K6 gap .124892614). Equality iff all conditional laws uniform on support C=1/m. D141 deterministic tail has negative h levels offset by positive; H3/K6 add positive; weighted Rphi positive. No Rphi≤0 candidate; Rphi≤0⇒R2≤0; no all-n lower bound.

## 5. Search guidance

1. Scan/exhaust16807 effective n18 s for K15=D141⊗H3; known best s=[0,0,0,0,2]; local s neighborhoods, coordinate order (Rphi order-dependent; D/target/Rfull invariant).
2. Vary K15: n15 shears from D141+H3 (Phase51; all sampled raised Rphi), D171/D149/n9bestRphi; append L3 with new s5.
3. General n18 block-triangular/arbitrary rank6 hitting K/twists: D141⊗K6min/K6star, D141⊗H3², n9bestRphi⊕..., non-product covers, coordinate permutations.
4. Rphi vs R2 separate: s5=2 lowers Rphi vs s0 but raises R2 (.50409→.51354); Rfull .1152→.000869.
5. Rphi≤0 needs average h≤0 with realizable weighted flow; no candidate; all-n proof open.

## Files

- `scripts/01_n18_probe.py` → `outputs/01_n18_probe.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Computed:** n18 s0 D1269,Rphi .874234634,R2 .504091658; neighbor s=[0,0,0,0,2] D1551,Rphi .866100713,R2 .513544026,Rfull .000869262 exactly D141⊗K6min; other14 neighbors .8968–1.203,15 random1.023–1.285; no sampled below .8661007. **Gain:** to beat D141 .569253 requires .29685 (34.3%) Rphi cut, unlikely/no evidence; no proof impossible. **Bounds:** Rphi≥R2,equality uniform conditionals; gaps .37014/.35256; no Rphi≤0; no all-n proof. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
