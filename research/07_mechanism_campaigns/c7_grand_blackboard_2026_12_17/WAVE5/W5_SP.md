# W5_SP — Wave 5 SP/ED: B/N85 diagonal statistics, n=5–6 collision search, and a KKT-local ED candidate obstruction

**Timeline:** tree-bba8c42c2ad1a828 · task w5-sp  
**Shared task:** task-47 (claimed; completing with this file)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE5/W5_SP.md` only. No commit; no other repository file written.  
**Corridor:** unchanged. This is a diagnostic/calibration memo; it proves no new upper bound and makes **no corridor claim** and **no admission claim**.

**Inputs read.** `WAVE4_INTEGRATION.md` (W5-05 row line 306; W4-SP/W4-C1N3 summaries and F6 ledger), `WAVE4/W4_SP.md` in full, `WAVE4/W4_C1N3.md` in full, `WAVE4_VERIFY.md`, `W3_C1SP.md` (definitions and §4), the phase-2 EM-1 note (`research/07_mechanism_campaigns/operation_c7_crash/phase2/entropy-mechanism/README.md:9-10,18-20`), the phase-3 `m1-sp5` README, the grid `minimizers_grid.npz`, and the W4 transient scans `/tmp/w4c1n3/mstart_n3_s*.npy`. All new computation was on `ssh wick`, CPU only (`OMP_NUM_THREADS=1`), transient scripts in `/tmp/w5sp/`; no GPU, no repository script added. Numeric values below are from those runs.

## 0. Bottom line

1. **B/N85 diagonal statistics (new).** At `s=.60`: B (support 85) `m=.0284386208659826`, `Δ=.158914260377`, `η=.292394607819`, `q_x=.707605392181`, `L_2=.115289565448`; N85 (support 83) `m=.0285412246204182`, `Δ=.166505903985`, `η=.308654990998`, `q_x=.691345009002`, `L_2=.123038763460`. Both track minima of Δ and L_2 occur at `.60`. At `.56` B=N85 (support 107): `Δ=.238241662285`, `q_x=.586594151137`, `L_2=.177807364425`. They do not change the `.60` or `.56` branch-record floors; at `.58` adding the continuation branches lowers the W4 grid summary to min `Δ=.179084723` (33-code) and min `L_2=.132104081` (B) (W4_SP printed grid minima .1973404/.1563968).
2. **New lowest-m KKT products at n=5 and n=6 from B.** `p_2⊗B` (n=5, support 1700) has `m=.0026521024615696`, `Δ=.167962627472`, `q_x=.533041356528`, `L_2=.125831253168`, beating the old n=5 product `p_1⊗p_2⊗p_2` (m=.00266933975469). `B⊗B` (n=6, support 7225) has `m=.0008087551567591`, `Δ=.158914260377`, `q_x=.500705392`, `L_2=.115289565448`, beating `p_2^{⊗3}` (m=.000811045654363). FISTA from perturbations returns to these values; they are product KKT points (stationary), not global certificates.
3. **n=5 multistart (120 starts per s; 10000 FISTA iterations).** No random start beats the structured lowest-m candidate. Pure random starts (83 per s) reach min m .0026965311 at `.60` and .0025122359 at `.56`; max q_x .4968050 at `.60` and .3688395 at `.56`. Overall max q_x among searched/structured n=5 KKT points: .564341577877 (`L67⊗p_2`, see point 4) and .550692593324 in the main multistart (`p_2⊗c33`) — ratios .93044 and .90794 of the two ED thresholds. **No ED candidate violation at n=5.**
4. **ED(.60,.10) is hit under W4_SP's own "KKT point" falsifier — but ED as defined (Argmin) is not refuted.** The W4 n=3 multistart scan contains one record (seed 3, support 67: `m=.0284877196342684`) that is a strict local KKT point with `q_x=.749156024475 > e^{-.3}=.740818220682` (ratio 1.01125) and `L_2=.096269335593<.1`; `Δ=.128528874954`, onres 8.3e-17, min off-slack 1.46384e-5, `W_SS` min eig .0348876>0. It is **not** in Argmin at `.60` (B has lower m), so it does not falsify ED as defined at W4_SP:74-75; it does falsify the all-KKT strengthening implied by W4_SP:144-145 and shows that **no KKT-only proof of ED(.60,.10) is possible**. Its square `L67⊗L67` is an n=6 KKT point with `q_x=.561234749006 > e^{-.6}=.548811636094` (ratio 1.02264), `L_2=.096269335593<.1`, support 4489 — an n=6 KKT violation. `L67⊗c33` (n=6) is ratio .99790 (just below); `L67⊗p_2` (n=5) ratio .93044 (below). The W4 scan-wide n=3 minima are `Δ=.128528875`, `L_2=.096269336` (not the branch floors .132092/.104430).
5. **n=6 multistart (32 starts per s; 6000 FISTA iterations).** No random start beats the structured lowest-m candidates. Pure random starts (20 per s) reach min m .0008336409 at `.60` and .0007594144 at `.56`; max q_x .4087171 at `.60` and .2694413 at `.56`. Overall max q_x is the structured product `c33⊗c33` .534415354072 at `.60` (ratio .97377 of .548811636094) and `p_2^{⊗3}` .353438713600 at `.56` (ratio .98015 of .360594940173). **No ED candidate violation at n=6 among searched global-like/local KKT points; the only n=6 violating point found is the local-KKT square in point 4.** An n=4 scan (100 starts at `.60`) gives max q_x .581937<.670320, no violation.
6. **Structural ED attempt: no proof; KKT-only routes are obstructed, global minimality is essential.** The exact identities reduce ED to an exponential lower bound on the weighted neighbour mass `η=Σ p_x a_x=p^T(W−I)p/m=1−q_x`; the n=3 strict local KKT point shows this cannot follow from KKT alone. Cap (`p_x≤m`, equality at B with `p_100=m`), marginal-product, submultiplicative tensorization (`q_x` of 33-code .731037 > `q_x(p1)q_x(p2)=.5802`), spectral/negative-λ_min and conditional-entropy routes were checked and do not give an upper bound on q_x. No explicit competitor map `p↦q` with `q^TWq<m` when q_x is large was found. **SP and ED remain OPEN; no point with Δ≤0 was found; W5-05 PASS criterion not met.**

## 1. Definitions and exact identities

Let `W_1=I+sA(C_7)`, `W=W_1^{⊗n}`, `p∈Δ`, `m=p^TWp`, `H=H(p)`, and for a KKT point (`Wp≥m1` with equality on `S=supp p`; we only use the equality part in the identities) put

- `Δ_n=(H(p)+ln m)/n`, `q_x=||p||_2^2/m`, `η=1−q_x`, `L_2=−ln(q_x)/n`;
- `q(x,y)=p_xp_yW_xy/m` (a symmetric joint law whose marginals are `p` at a KKT point, since `(Wp)_x=m` on `S`), `a_x=1−p_x/m=((W−I)p)_x/m`.

Exact identities (same as W4_SP:21-39 / EM-1; rechecked on every branch below to roundoff):

    n Δ_n = H(p)+ln m = Σ_{x∈S} p_x ln(m/p_x),
    q_x = ||p||_2^2/m = Σ_x q(x,x) = 1−η,
    η = Σ_{x∈S} p_x a_x = p^T(W−I)p/m,    0≤a_x≤1,
    Δ_n ≥ −(1/n) ln(q_x) = L_2 ≥ η/n .

Here the notation needs one clarification. W4_SP:147 writes `η=s p^T A p/m`; that is literally the n=1 identity with `A=A(C_7)`. For general n, `W−I` is not `s` times the unweighted adjacency of `C_7^{\boxtimes n}`: the expansion of `(I+sA)^{⊗n}` contains products over nonempty coordinate subsets. With `B=(W−I)/s` (the weighted graph operator on the product), the correct general identity is `η=s p^T B p/m`. Numerically `Σ p_x a_x`, `p^T(W−I)p/m` and `1−q_x` agree to <1e-15 on every row used here.

ED(s0,c) from W4_SP:74-75 is the statement: for every n and every `p∈Argmin m_n(s0)`, `q_x≤e^{-cn}`. By the identities it is equivalent to

    η ≥ 1−e^{-cn}   ⇔   p^T(W−I)p ≥ (1−e^{-cn}) p^T W p   ⇔   m ≥ e^{cn}||p||_2^2 ,

and, via the diagonal chain, it implies SP with the same c: `Δ_n ≥ L_2 ≥ c`. The converse is not asserted.

Two further exact facts used below: `q_x` multiplies on products (`q_x(p⊗r)=q_x(p)q_x(r)`), and `Δ_{n+m}=(nΔ_n+mΔ_m)/(n+m)`.

## 2. B/N85 diagonal statistics

Read from W4's stored branch tracks `/tmp/w4c1n3/m85B_up_path.npy`, `m85B_down_path.npy`, `m85_up_path.npy`, `m85_down_path.npy` (all `p` are full 343-vectors with zero outside the support). Recomputing `m=p^TWp`, `H`, `Δ`, `η=1−||p||^2/m` and `L_2` from `p` reproduces the stored m to ≤3.5e-17 (B) / 3.2e-17 (N85), stored Δ for N85 to ≤1.7e-16, and every identity in §1 to roundoff. Selected rows (full table in the machine data):

| s | branch | supp | m | Δ | η | q_x | L_2 |
|---:|---|---:|---:|---:|---:|---:|---:|
| .600 | B | 85 | .028438620866 | .158914260377 | .292394607819 | .707605392181 | .115289565448 |
| .600 | N85 | 83 | .028541224620 | .166505903985 | .308654990998 | .691345009002 | .123038763460 |
| .590 | B | 85 | .028247316281 | .169108802887 | .309865300522 | .690134699478 | .123622827936 |
| .590 | N85 | 87 | .028330254520 | .180770860986 | .330304302840 | .669695697160 | .133643951038 |
| .580 | B | 87 | .028041967199 | .179628999304 | .327203413489 | .672796586511 | .132104081298 |
| .580 | N85 | 90 | .028101286272 | .192496834952 | .349843422898 | .650156577102 | .143514019084 |
| .570 | B=N85 | 99 | .027809556898 | .207982118447 | .365743320871 | .634256679129 | .151767183269 |
| .560 | B=N85 | 107 | .027539980651 | .238241662285 | .413405848863 | .586594151137 | .177807364425 |
| .5552 | B | 123 | .027392192844 | .261252878701 | .447881794911 | .552118205089 | .197997705325 |
| .555 | N85 | 125 | .027385663624 | .261104027549 | .448114788795 | .551885211205 | .198138401682 |

Track extents: B has 112 rows on [.5552,.60] (112 = the union of the two W4 files; N85 has 90 rows on [.555,.60]). Along both tracks the minimum Δ and minimum L_2 are at `.60` (B .158914/.115290; N85 .166506/.123039); `q_x` is largest at .60. At .56 the B and N85 tracks have merged (same support-107 point).

**Record comparison.** At `.60` the branch-record diagonal floor is unchanged: 33-code gives `Δ=.132092123`, `q_x=.731037177`, `L_2=.104430322`; B/N85 are above it. At `.56` the floor is unchanged: p2 gives `Δ=.215675552`, `q_x=.707030309`, `L_2=.173340872`; B/N85 .238242/.177807. At `.58` the W4_SP "grid summary" values (.1973404/.1563968, from p2/p4) are lowered once the tracked continuations are included: 33-code `Δ=.179084723`, B `L_2=.132104081`. (W4_SP's summary table was built from its displayed grid rows only.) Note also that at .60 the min-Δ branch (33-code) is **not** the min-m branch (B); if B is the global minimiser, its own diagonal values are `Δ=.158914`, `q_x=.707605`, `L_2=.115290`. These remain branch-level numerical statements; no global optimality of B is certified (W4_VERIFY §1, W5_C1).

## 3. n=5/6 search and product records

### 3.1 New lowest-m product KKT candidates

If `p` and `r` are KKT on supports `S`,`T` with values m_p,m_r, then `p⊗r` is KKT on `S×T` with value `m_pm_r`: `W(p⊗r)=m_pm_r(p⊗r)` on the product support; off-support entries are `(Wp)_x(Wr)_y≥m_pm_r` (for a KKT point the off-support gradient is ≥m, as W4_C1N3 uses). Products therefore give valid stationary test points, not global certificates.

| object | n | supp | m | Δ | q_x | L_2 |
|---|---:|---:|---:|---:|---:|---:|
| p1⊗p2⊗p2 (old n=5 product) | 5 | 2000 | .002669339755 | .211334303305 | .436972077357 | .165577196 |
| **p2⊗B (new n=5 lowest m)** | 5 | 1700 | **.002652102462** | .167962627472 | .533041356528 | .125831253168 |
| p2⊗c33 | 5 | 1320 | .002667584872 | .151869344932 | .550692593324 | .119315706474 |
| p2⊗p73 | 5 | 1460 | .002666680486 | .17004453 | .51729027 | .13183022 |
| **B⊗B (new n=6 lowest m)** | 6 | 7225 | **.000808755157** | .158914260377 | .500705392 | .115289565448 |
| p2⊗p2⊗p2 (old n=6 product) | 6 | 8000 | .000811045654 | .181535178115 | .42747362 | .141643780 |
| c33⊗c33 | 6 | 4356 | .000818225401 | .132092122810 | .534415354072 | .104430320958 |
| c33⊗B | 6 | 5610 | .000813476498 | .14550319 | .51728585 | .10985994 |

The new n=5 record improves on the old n=5 product by 6.42e-3 relative (.002652102/.002669340); the new n=6 record improves on p2^3 by 2.82e-3 relative. Both have q_x safely below their ED thresholds (.60653 and .54881). No other product of the known n=1,2,3 branches beats them at .60 (checked all integer partitions up to n=6; table rows above are the relevant extrema). At .56 the lowest known products remain p1⊗p2⊗p2 (n=5; =p2⊗BLK since BLK=p1⊗p2 in the grid) m=.002510286641 and p2^3 (n=6) m=.000757627620; B-based products are higher m at .56 (B⊗p2=.002510627205; B⊗B=.000758450534).

### 3.2 n=5 multistart at s=.60 and .56

Protocol: FISTA with exact simplex projection and step `1/(1+2s)^n` for the objective `p^TWp` (gradient 2Wp), so the Lipschitz constant used is `2(1+2s)^n`. 120 starts per `s`: 5 fixed starts (uniform + 4 product starts: p1p2p2, p2⊗B, p2⊗c33, p2⊗p73), plus 115 starts from Dirichlet(0.2/0.5/1), Dirichlet(.05), uniform on random supports of 300–3000 states, perturbed products, random products, mixtures with a known product, and lognormal weights. 10000 iterations. All 120 finals at .60 have on-support KKT residual ≤2.9e-7 and positive min off-support slack (minimum 1.7e-10); at .56, 117/120 have positive slack and max on-residual 4.7e-6 (approximate KKT points; the exact product candidates have residuals 1e-17).

| s | lowest m (start) | best pure-random m | max q_x (point) | max pure-random q_x | min Δ | min L_2 | ED threshold | max ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .60 | .002652102462 (p2⊗B) | .0026965311 | .550692593 (p2⊗c33) | .4968050 | .151869345 | .119315706 | .606530660 | .90794 |
| .56 | .002510286641 (p1p2p2) | .0025122359 | .419015962 (p2⊗p73) | .3688395 | .222575736 | .173969253 | .427414932 | .98035 |

No pure-random start found any point with q_x above the pure-random maxima shown; no searched point violated the corresponding ED threshold. A targeted follow-up with the n=3 local point of §4 (not in the 120 starts above) gives `L67⊗p_2` at n=5: m=.002656681269, Δ=.149731396, q_x=.564341577877, L_2=.1144191153, support 1340, onres 1.1e-15, slack 1.4e-6; FISTA from it and from a 1% perturbation returns to the same values. It is the largest known n=5 q_x and is still below the .606530660 threshold (ratio .93044). No n=5 ED candidate violation was found.

### 3.3 n=6 multistart at s=.60 and .56

Protocol identical; 32 starts per `s` (5 fixed: uniform, B⊗B, p2^3, c33⊗c33, c33⊗B; 27 additional from the same families as above), 6000 FISTA iterations. At .60, 25/32 finals have on-residual <1e-6 and all <1e-3; at .56, 22/32 have on-residual <1e-6 and all <1e-3 (FISTA interpolation; the product seeds are exact to 1e-17).

| s | lowest m (start) | best pure-random m | max q_x (point) | max pure-random q_x | min Δ | min L_2 | ED threshold | max ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .60 | .000808755157 (B⊗B) | .0008336409 | .534415354 (c33⊗c33) | .4087171 | .132092123 | .104430321 | .548811636 | .97377 |
| .56 | .000757627620 (p2^3) | .0007594144 | .353438714 (p2^3) | .2694413 | .215675552 | .173340872 | .360594940 | .98015 |

No searched n=6 point violates its ED threshold; the max values are again product points. (Pure-random means Dirichlet, random-cell, random-product, lognormal and uniform starts; perturbed/mixed known products are counted as structured in the summary above and never beat the structured products either.)

### 3.4 n=4 diagnostic

A 100-start FISTA scan at `n=4, s=.60` (3 known products + 97 Dirichlet/sparse/mixture/lognormal starts, 20000 iterations) gives max `q_x=.581937193` (support 284, m=.00883703, Δ=.168121068, `L_2=.135348188`, on-residual 2.1e-10, min slack 5.4e-7), well below the n=4 ED threshold `e^{-.4}=.670320`. Min Δ .168121 and min L_2 .135348 improve the local n=4 diagonal records relative to the product p4 (.181535/.141644) but remain above .1. No n=4 violation.

## 4. ED candidate audit and the n=3 / n=6 KKT-local obstruction

The two W4_SP pre-registered candidates were `ED(.56,.17)` and `ED(.60,.10)`. We evaluated q_x on all recorded branches and searches above, and then re-read the 4809-record W4 n=3 multistart scan (8 seeds at .60 plus 9 other s values; supports recorded in `/tmp/w4c1n3/mstart_n3_s*.npy`; counts 2413 + 2396 = 4809, matching W4_C1N3 §2.5). The key record is `mstart_n3_s0.6000_B300_it10000_seed3.npy`, index 0.

**L67 (the n=3 violator).** support 67; `m=.0284877196342684`, `H=3.94386879945648`, `Δ=.128528874954498`, `q_x=.749156024474537`, `η=.250843975525463`, `L_2=.0962693355928741`; on-support KKT residual 8.3e-17; min off-support slack 1.46384e-5; `W_SS` minimum eigenvalue .0348876269>0 (so it is a strict local minimum on its face, not just a KKT point). It satisfies `q_x>e^{-.3}=.740818220681718` by a factor 1.01125, i.e. `L_2<.1`. This is the seed-3 .60 scan minimum noted in W4_C1N3 §2.5 (support 67, m=.0284877196343); its Δ is below the 33-code branch Δ=.132092123. It is not in Argmin at .60: B has `m=.028438620866<.028487719634`.

**Its square.** `L67⊗L67` at n=6: support 4489, `m=.000811550169961`, `Δ=.128528874954`, `q_x=.561234749006`, `η=.438765250994`, `L_2=.096269335593`; on-residual 4.9e-18, min off-support slack 4.2e-7. Since `W_SS` of L67 is positive definite, the Kronecker support Hessian is positive definite; this is a strict local KKT point. It exceeds `e^{-.6}=.548811636094` by a factor 1.02264 and has `L_2<.1`. `L67⊗c33` at n=6 has `q_x=.547660905221` (ratio .997903) and `L_2=.100349828`; it is just below the threshold. `L67⊗p_2` at n=5 has q_x .564341578 (ratio .93044), below.

**Threshold audit table (max q_x found among KKT/local points).**

| n | s | max q_x (source) | ED threshold | ratio | verdict |
|---:|---:|---:|---:|---:|---|
| 3 | .60 | .749156024 (L67) | .740818221 | 1.01125 | **violates all-KKT form** |
| 3 | .56 | .582110174 (W4 scan) | .600495579 | .96938 | no |
| 4 | .60 | .581937193 (new scan) | .670320046 | .86813 | no |
| 5 | .60 | .564341578 (L67⊗p2) | .606530660 | .93044 | no |
| 5 | .56 | .419015962 (p2⊗p73) | .427414932 | .98035 | no |
| 6 | .60 | .561234749 (L67⊗L67) | .548811636 | 1.02264 | **violates all-KKT form** |
| 6 | .56 | .353438714 (p2^3) | .360594940 | .98015 | no |

(The n=6 row uses the constructed product; the largest q_x reached in the n=6 multistart search itself is .534415354, ratio .97377. The global n=2 branch p2 has q_x .753303 (.60) and .707030 (.56), below the n=2 thresholds .818731/.711770; a re-run of the phase-2 `kkt_bias_search2.py` local scan gives local-KKT max q_x .303591 (.60) and .291616 (.56), also far below. n=1 p1 is .770042/.766207.)

**Important erratum to W4_SP's falsifier wording.** W4_SP:144-145 says "A KKT point at s=.60 with q_x > exp(-0.10 n) would falsify this candidate (not SP)." As defined at W4_SP:74-75, ED quantifies only over `p∈Argmin m_n(s0)`. A non-global KKT point (L67, or its square) therefore does **not** falsify ED; it falsifies only the stronger "for all KKT points" statement. We state both readings explicitly: the all-KKT strengthening at (.60,.10) is FALSE (n=3 witness L67, n=6 witness L67²), while ED-as-defined remains OPEN and unrefuted. Likewise W4_SP's "record-level numerical floor .132092123 / diagonal L2 .104430322" are floors over the tracked global-ish branch list, not over all KKT points: over the 4809 W4 n=3 scan records the minima are Δ=.128528875 and L_2=.096269336, both at L67. These corrections do not change any grand-branch calibration or SP's status.

## 5. Structural ED attempt

**Reduction.** Use §1. ED is exactly: for all n, all global minimisers p, the weighted neighbour mass satisfies `η=Σ p_x a_x ≥ 1−e^{-cn}` (equivalently `p^T(W−I)p ≥ (1−e^{-cn})m`, or `m ≥ e^{cn}||p||^2`). The diagonal chain gives `Δ≥L_2≥η/n`, so a proof of the exponential η lower bound would prove SP at the same c. No such proof was obtained. The following routes were checked; each is either insufficient or obstructed.

1. **KKT-only route is dead.** L67 (§4) is a strict local KKT point satisfying all first-order relations at n=3, s=.60, but has `q_x>e^{-.3}`. Therefore any inequality derived from `p≥0, Σp=1` and `(Wp)_x=m` on support (`a_x=1−p_x/m`, `η=Σp_xa_x`, etc.) must fail to prove `q_x≤e^{-cn}` with c=.10. A valid proof must use global minimality in an essential way, for instance an explicit competitor construction `p↦q` (with `q^TWq<m` whenever `q_x` is large), or a global-optimality inequality that is false for local minima.
2. **Cap `p_x≤m` is tight at B.** From `W_xx=1` and `(Wp)_x=m`, `a_x≥0` i.e. `p_x≤m`, so `q_x≤p_max/m≤1`. At B the bound is attained: the support-85 witness has `p_100=m=.028438620866` (exactly in the W4 weight list), so no universal strengthening `p_x≤(1−ε)m` and no pure cap argument can prove ED.
3. **Tensorization is not submultiplicative.** `q_x` multiplies on products and `Δ` is a weighted average on products, but `q_x(C33,3)=.731037 > q_x(p1)q_x(p2)=.5802` (and `>.7700^3` etc.). One cannot bootstrap ED from n=1,2 factors or assume `q_x(n+m)≤q_x(n)q_x(m)`: n=3 already violates that inequality on the tracked branches.
4. **Marginal-product bound fails.** For 33-code at .60, the one-coordinate marginals have `q_x` values .46241,.46819,.46514, product .100698, while `q_x` of the joint is .731037 (ratio 7.26). Hence no product-of-marginals bound can control `q_x`; correlations increase collisions.
5. **Spectral/Fourier routes do not bound `q_x`.** At .60, `W_1` has eigenvalues 2.2, 1.748188 (×2), .7330 (×2), −.081163 (×2) — `λ_min<0`, so W is not PSD and no Rayleigh-quotient lower bound is available. In Fourier variables `q_x = Σ_ξ|\hat p(ξ)|^2 / Σ_ξ λ_ξ|\hat p(ξ)|^2` with `λ_ξ=∏_i λ_{ξ_i}`; the phase-3 bound using `|\hat p(ξ)|≤1` is negative at n=5 already and gives nothing (Phase-3 m1-sp5 README §5c).
6. **Conditional entropy gives the wrong direction.** The exact bridge identity `H(Y|X)=n(Δ+Λ ln(1/s))` and the conditional atom bound `H(Y|X)≥h_2(q_x)` (Jensen on the atom `q(x|x)=p_x/m`) hold; e.g. at 33-code, .6176 ≥ h_2(.731037)=.5823. This is a lower bound on conditional entropy in terms of `q_x`, not an upper bound on `q_x`. The conditional/Rényi bounds screened in W4_SP §2.1 remain valid but weaker than the diagonal route.
7. **Second-order/minimality tests.** Minimality gives `q_A^TWq_A≥m` for every truncation and the local PSD Hessian conditions; none of these produced an inequality on `q_x` beyond `q_x≤1`. The covariance blocks and the `Θ≥0` route only give the already-open `\Theta` statements (W4_C1N3 §4). Random coordinate/translation symmetrization of L67 increases m (m .03083/.03104), so it is not a competitor map either.

**Status.** SP is OPEN (no all-n entropy floor proved; no point with Δ≤0 found). ED is OPEN as an Argmin statement; its all-KKT form is false at (.60,.10) (L67 at n=3, L67² at n=6). The W5-05 PASS criterion — proof of ED, or a KKT/global point with Δ≤0 killing SP — is not met. No corridor claim.

## 6. Status ledger and reproduction

| item | status after this file | evidence |
|---|---|---|
| B/N85 diagonal statistics | computed; branch-level NUMERICAL | §2; stored tracks reproduced to 1e-16 |
| B/N85 effect on branch floors | no change at .56/.60; at .58 lowers W4 grid summary | §2 |
| new n=5 lowest-m candidate p2⊗B | NUMERICAL lowest-of-record product; not global | §3.1 |
| new n=6 lowest-m candidate B⊗B | NUMERICAL lowest-of-record product; not global | §3.1 |
| n=5 multistart (120/s) | no ED candidate violation; searched max ratio .980 | §3.2 |
| n=6 multistart (32/s) | no ED candidate violation; searched max ratio .980 | §3.3 |
| n=4 diagnostic (100 starts) | no violation; new local Δ/L2 records .168121/.135348 | §3.4 |
| n=3 W4 scan re-audit | 1 of 2396 records at .60 violates all-KKT ED(.60,.10): L67 | §4 |
| all-KKT ED(.60,.10) | **FALSE** (local KKT witness L67 n=3; L67² n=6) | §4 |
| ED as defined on Argmin | **OPEN; not refuted** | §4-5 |
| branch-record diagonal floor at .60 | .132092123 / .104430322 (33-code); B has .158914/.115290 | §2 |
| all-KKT n=3 floor | Δ=.128528875, L2=.096269336 (L67; not a global branch) | §4 |
| structural ED proof | not obtained; KKT-only impossible; global minimality essential | §5 |
| SP / any Δ≤0 point | OPEN; none found | §0-5 |

**Reproduction (wick, CPU-only; scripts in `/tmp/w5sp/`; no repo script added).**
`core.py` (W1, tensor apply, simplex projection, stats, product; apply checked against dense `np.kron` at n=2/3/5, max error <1.4e-17); `branch_diag.py`, `branch_compare.py`, `marg_qtest.py`; `seeds_probe.py`; `multistart.py` (main runs `python3 multistart.py 5 .60 120 10000 101 4`, `... 5 .56 120 10000 202 4`, `... 6 .60 32 6000 303 4`, `... 6 .56 32 6000 404 4`); `n4_scan.py 100 20000 4 555`; `scan_orig.py` / `verify_violator.py` / `scan_dedup.py` (re-read the original 8 W4 .60 seed files only — other seed files appeared in the same directory later and were excluded); `l67_products.py`, `n5_l67seeds.py`; `n2_qx_check.py`. Inputs: `/tmp/w4c1n3/mstart_n3_s*.npy`, `/tmp/w4c1n3/{m85B_up_path,m85B_down_path,m85_up_path,m85_down_path,b73_warm_path,block_warm_path,c33_warm_path}.npy`, `research/07_mechanism_campaigns/operation_c7_crash/phase1/itgap-proof/minimizers_grid.npz`. All numeric values quoted above were produced by those scripts; no shared author module was imported for the q_x computations except for the verification of stored `m`/`Δ`.

*End of W5_SP. No commit. No corridor claim.*