# W3 Phase-32 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-165, tree-6be26c8968d658d3). **Scope:** only `runs/phase32/pod_s_spectral/w3_3moment_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. G3 moment theory on Y∈[0,L3=ln3]

Y=−lnC; f=e^{-y}; R2=RJ+Σg. For μ,v,k3 central, γ=k3/v^{3/2}, solve p=(1−γ/√(γ²+4))/2 (weight at upper node b), d=√(v/(p(1−p))), a=μ−p d, b=μ+(1−p)d. If 0≤a<b≤L3:
\[
G3=\mu+\ln[(1-p)e^{-a}+p e^{-b}].
\]
`{1,y,y²,y³,e^{-y}}` has Wronskian **12e^{-y}>0** (extended T-system); f^{(4)}=e^{-y}>0. The dual cubic is the Hermite interpolant q at a,b; error f−q=e^{-ξ}/24 (y−a)²(y−b)²≥0, so q≤f and matches first3 moments; hence G3 is a rigorous lower bound given moments. If nodes leave[0,L3], boundary Radau/Lobatto principal representations replace this. **Equality G3=g_actual iff actual Y law is supported exactly on two nodes {a,b} with weights {1−p,p}**; any 2-atom law is exactly reproduced; nondegenerate 3-atom laws have strict slack.

## 2. Baseline G3 values / certification

Baseline rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]], C_min=.530629349>1/3.

| i | μ | v | k3 central | γ | p(b) | a | b | g actual | G3 | g−G3 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|1|.430449407|0|0|—|—|—|—|0|0|0|
|2|.201015804|.004798711|+.000480695|1.446049|.207041|.165619|.336584|.002319436706|**.002319436706**|1.4e−16|
|3|.510114941|.029922283|−.012927570|−2.497611|.890289|.017353|.570839|.017281463891|**.017264762491**|1.67014e−5|
|4|.200706920|.001457489|+.000012313|.221295|.445012|.166521|.243341|.000726528389|**.000726520848**|7.540e−9|
|5|0|0|0|—|—|—|—|≈0|0|≈0|
|6|.313551502|.012613254|−.002744899|−1.937696|.847916|.048367|.361116|.006785899881|**.006774367227**|1.15327e−5|
|7–9|0|0|0|—|—|—|—|0|0|0|

All nodes inside[0,1.098612]; max b=.570839<ln3. Hermite dense-grid check max(q−f)≤0. Level2 is 2-atom exact; levels3/4/6 are 3-atom with tiny slack; losses total **2.824159e−5** (0.104% of gap; G3 captures99.896%).

**Sums:** Σg=.027113328867; **ΣG3=.027085087272**; loss .000028241595.
\[
R_J+\sum G3=-.020822570100+.027085087272=\mathbf{+.006262517172>0}.
\]
Thus 3-moment bound certifies positive \(R_2≥.006262517172\), **c3=.000695835241 per level**, vs actual c0=.000698973196 (99.55% of c0; residual slack .0000282416). This is a conditional per-level analytic/Hermite certificate given baseline moments/node feasibility; float64, no rational interval enclosure yet.

## 3. Support / G2 comparisons

- G2 support [0,ln7]: ΣG2=.015618537; RJ+ΣG2=−.005204033 (fails).
- G2 tighter universal support [0,ln3]: ΣG2=.019878463; RJ+ΣG2=**−.000944107** (still fails).
- G2 baseline-observed support C≥.530629349 (Y≤.633691526): ΣG2=.023962102; RJ+ΣG2=**+.003139532>0** (c2=.000348837) — baseline-specific atomic info.
- Atomic envelope: known exact C values give exact per-level g; Σg=R2−RJ=.027113329 recovers actual R2. Data-specific. G3 unaffected by tighter support because Gaussian nodes already inside[0,Lmax]; support tightening only improves G2.

## 4. All-n obstruction / status

No general proof of ΣG3≥−RJ+c n: requires uniform moment control, node feasibility inside[0,ln3], and relation to RJ; none proved. Baseline passes c3=.000695835 but c0 is single-crystal empirical. G3 nonconvex jointly; boundary principal representations change formula/weaken bounds if nodes exit. 4-moment/atomic constraints would remove 3-atom slack and recover c0; distribution-specific. R2≤Rphi; baseline Rphi=.516432 positive. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.

## Files

- `scripts/01_g3.py` → `outputs/01_g3.json`
- `README.md`, `submission.md`
