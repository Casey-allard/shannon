# Phase 92 / Pod S / worker `c7-s-w1` — EXACT Held-Karp order DP on n18 D2069: benchmark already globally Rphi-optimal

**Write scope:** only `runs/phase92/pod_s_spectral/w1_n18_exact_order_dp/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Full-kernel MITM/direct D rebuild; no D-slicing.

## Bottom line — exact optimum, NO lower n18 Rphi

- Exact subset/Held-Karp DP over **ALL 2^18=262,144 coordinate subsets (18·2^17=2,359,296 transitions)** on full D2069 probability law, computed by C++ helper (source `scripts/order_dp.cpp`, binary removed after run).
- **Rphi minimum = baseline .8201487036600725** (full direct p36/fast stats; given .8201487036600299 rounding). DP mincost φ=**4.56522267466744**; target=**3.7450739710074656**; DP-implied Rphi=4.56522267466744−3.7450739710074656=**.820148703659974**; difference vs direct baseline **−9.86e−14** rounding. **Identity order is among the global optima.**
- **NO lower Rphi than baseline; no new n18 record; no propagation triggered.**
- **Exact tie count at tolerance1e−11: 362,880 (=9!) optimal coordinate orders for Rphi** (out of18!=6,402,373,705,728,000). Independent w2 DP agrees dpPhi4.56522267466749, ways_optimal_Rphi362880. The large tie factor explains why previous order searches found baseline remains best.
- Secondary minima (lower R2/RJ but **higher Rphi**, not Rphi records): **R2 min=.13508147348261668** (baseline .5210083565050341) at order `[3,10,1,6,5,7,0,8,14,4,2,9,11,12,13,15,16,17]`, tie count **276,480**; its Rphi=**1.03369668395255** > baseline. **R_J min=.03312855932843828** (baseline .37155022607158417) at order `[3,10,5,7,1,6,2,13,4,14,0,8,9,11,12,15,16,17]`, tie count **2,822,400**; its Rphi=**1.032953299770027** > baseline. Secondary only.

## 1. DP method / recurrence validation

- Recurrence: for fixed D and probability p, cost(S,j)=Σ_{blocks of prefix S} mass_b·φ(Σ_c (mass_{b,c}/mass_b)^2), similarly R2=Σ mass_b(−ln C), R_J=−ln(Σ mass_b C); Rphi(order)=Σ steps cost−target. Depends only on subset S,j → Boolean-lattice DP exact.
- C++ `order_dp.cpp`: reads full D2069 rows digits∈{0,1,2} and p; computes all collision masks; evaluates step costs from full row groups; DP over all2^18 states; output mincost, optimal order, count within1e−11. Runtime **40.93s** total (cost table40.86s; DP phi/R2/RJ done quickly). No D slicing; full D rows/weights used.
- **Tiny brute check:** n=4 first coordinates of same D: enumerated all24 orders directly; DP mincost=brute mincost=**2.6035064107597066** (diff0.0), unique optimum order `[0,1,2,3]`; recurrence confirmed.
- **Full-kernel validation of reconstructed orders** (`03_validation.json`, n18 full MITM9+9 split of full D, hit117648): baseline identity D2069,hitbad0,Z=5.836946568352741,Rphi=.8201487036600725,R2=.5210083565050341,RJ=.37155022607158417,Rfull=−.36613454723494376,Ea6.359843424194515,target3.7450739710074656,Cfull.03408358381113028,EC saved; R2-opt order validated D2069,hitbad0,Rphi1.03369668395255,R2=.13508147348261668,RJ=.039296166247986264; RJ-opt order validated D2069,hitbad0,Rphi1.032953299770027,R2=.16295674200221288,RJ=.03312855932843828. DP-implied R2/RJ differences ≤2.4e−13.
- R2/RJ optimal orders are NOT Rphi optimal (higher Rphi1.03); do not conflate secondary minima with lower Rphi. All Rphi-optimal orders tie count362880; identity one of them.

## 2. Propagation

Since **no lower n18 Rphi** found, no propagation: n27=n18⊕n9 remains1.239113990876739144, n39 M⊕N1.7670465138281481, n48 2.186011801045, n60 2.713944323996268 unchanged. No new claims.

## 3. Limits / caveats

- DP is exact over coordinate orders for fixed D rowspace (no change of code); tie count computed with floating tolerance1e−11; tiniest numerical differences ~1e−13. No lower beyond baseline; no Rphi≤0; no finite-only `Theta(C7)` claim; corridor unchanged.
- Source C++ binary was removed after run; source kept. Dump input `outputs/n18_D_p.txt`; raw DP outputs `test_order_phi/R2/RJ.json`; validated `outputs/03_validation.json`, `02_order_dp.json`, `summary.json`.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n18_lib.py`, `01_dump_n18D.py`, `order_dp.cpp`, `03_validate_and_brute.py`.
- `outputs/n18_D_p.txt`, `order_dp.log`, `test_order_phi.json`, `test_order_R2.json`, `test_order_RJ.json`, `03_validation.json`, `02_order_dp.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
