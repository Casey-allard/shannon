# W6_SP — Wave 6 W6-02: SP/ED-as-Argmin — endpoint optimal-face structure, global-minimality bounds, competitor screen, and re-bookkeeping

**Timeline:** tree-bba8c42c2ad1a828 · task w6-sp  
**Shared task:** task-55 (claimed at revision 2; owner w6-sp; completing with this file)  
**Date:** 2026-12-17  
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_SP.md` only. No commit; no other repository file written.  
**Corridor:** unchanged. This is a diagnostic/calibration memo: it proves no new upper bound and makes **no corridor claim** and **no admission claim**.

**Inputs read.** `WAVE5_INTEGRATION.md` (in particular §3.4, §5, §6.2), `WAVE5/W5_SP.md` in full, `WAVE4/W4_SP.md` in full, `WAVE3/W3_C1SP.md` §1–§4, `WAVE5_VERIFY.md` verdict header/scope (W5-SP was diagnostic and not a W5 verification item), and — for cross-wave context only — the bottom-line sections of `WAVE6/W6_C1.md` and `WAVE6/W6_B3.md`. Prior-art queries on wick: `uniform entropy floor SP Delta minimiser`, `u1 optimal face entropy minimizer theta`, `marginal collision bound minimizer conditional energy m_n`; no prior hit gives an all-n floor or the u1 face argument below. All new computation was CPU-only on `ssh wick` (`OMP_NUM_THREADS=1`), transient scripts in `/tmp/w5sp/`; no GPU, no repository script added, no commit.

**Status words.** `PROVED (algebra)` = elementary proof written here; `exact structural` = exact algebraic statement with a written proof; `NUMERICAL` = floating-point diagnostics at recorded/near-record points, not global certificates; `OPEN`, `REFUTED (all-KKT reading)`. `Argmin` means the true global minimiser set of `m_n(s)`.

---

## 0. BOTTOM LINE

1. **No proof of ED-on-Argmin and no all-n SP proof was obtained. ED-as-Argmin and SP remain OPEN and are not refuted.** No global or KKT point with `Delta<=0` was found. The all-KKT strengthening of ED(.60,.10) remains **FALSE** (L67 at n=3, L67² at n=6; W5_SP), and is not an ED(Argmin) counterexample. Nothing here reopens that route or moves the corridor.
2. **New exact endpoint structure at u1 (all n), and the resulting finite entropy problem.** At `u1 = 1/(2cos(pi/7)) = 0.5549581320873712`, `W_1(u1)` is PSD of rank 5 with eigenvalues `{7/theta, 1.69202147^2, 0.753020396^2, 0^2}` and `7/theta = 2.109916264174742`. Writing `W_1 = (7/theta) Pi_0 + R`, `Pi_0=J/7`, `R>=0`, the tensor expansion gives **`W^{tensor n} - theta^{-n} J^{tensor n} >= 0` for all n**. Hence `m_n(u1) = theta^{-n}` for all n, and its Argmin face is the linear slice `M_n = Delta ∩ ker(W^{tensor n} - theta^{-n} J^{tensor n})` of dimension **`7^n - 5^n + 1`** (n=1:3, n=2:25, n=3:219). This recasts the endpoint entropy floor as a finite-dimensional concave minimisation over a polytope. Numerically: n=1 all 7 vertices are cyclic shifts of p1 (`H=1.527637785`); n=2 4000 random LP vertices give minimum `H=2.846534263141339 = H(p2)` (at a coordinate shift of stored p2), and LP descent is stuck; n=3 the known product `p1⊗p2` has `H=4.374172048` while 4000 random LP vertices only reach `4.434011773`. **Conjecture at u1:** the worst-case (minimum) entropy is attained by p2-tensor powers, giving `min_{p in Argmin} Delta_n(u1) = 0.224005244` for even n and `0.224005244 + 0.104370653/n` for odd n (infimum `.224005244`). **But u1 is excluded from the SP window, and the endpoint floor does not carry over:** along the n=2 branch `Delta_2` falls `.224005 -> .215676 -> .197340 -> .181535` at `.56/.58/.60`, and for `s>u1` the zero eigenvalue of `W_1` becomes negative (at `.60` `lambda_min(W_1)=-.081163`), so no PSD certificate remains. No proof is obtained even at u1.
3. **New elementary global-minimality consequences (proved, all n).** If p is a global minimiser at n and A is any k-coordinate subset with marginal `p_A`, then `||p_A||_2^2 <= m_n(s)/m_{n-k}(s)`; equivalently every conditional law `p(·|X_A=x_A)` has energy `>= m_{n-k}(s)` because all off-diagonal terms of `W_A` and all conditional energies are nonnegative. Verified numerically (e.g. 33-code k=1 collision `.14527 <= .30673`, k=2 `.03988 <= .09320`; p2 k=1 `.14833 <= .30384`). These are correct exact consequences of global minimality, but Rényi/Shannon monotonicity turns them only into `H(p) >= k ln theta`, i.e. at k=n nothing beyond `Delta>=0`; they give no n-uniform positive `c` (bounds are loose).
4. **Competitor/exchange screen is negative.** A battery of 22 transformations (conditioning on a coordinate slice, marginals, product of marginals, power tilts, top-k truncations, cyclic symmetrisation, the Gibbs-Y law, mixtures with a delta) evaluated on L67, 33-code, B, p2 and p1 never lowers the energy: the smallest energy ratio over all nontrivial transforms is `1.00094` (L67), `1.00076` (33-code), `1.00134` (B), `1.00061` (p2), `1.00083` (p1); the Gibbs-Y law has ratio exactly 1 (stationarity). No explicit competitor/exchange map `p -> q` with `q^T W q < m` when `q_x` is large was found. KKT-only ED routes stay dead (L67).
5. **New ED diagnostic (n=4, s=.56).** 120 FISTA starts (20,000 iters) give max `q_x = .499891857826` at `p2⊗p2` vs threshold `e^{-.68} = .506616992366` (ratio **.98672**), min `Delta=.215675552477`, no violation. Together with W5 (n=2 ratio .9934, n=3 .9694, n=5 .9803, n=6 .9802 for the .56 candidate) the max ratios sit 1–3% below the boundary: ED candidate constants are close to the empirical rates, so any ED proof would be near-sharp. No violation of ED(.56,.17) or ED(.60,.10) was found.
6. **All-KKT SP: no simple Delta=0 uniform-independent-set KKT witness at n<=3.** Uniform on an independent set C is KKT (indeed a strict local minimum on its face) iff `(W 1_C)_y >= 1` for all `y` not in C at s=.60. Summing gives `|C|(1+2s)^n >= 7^n`: impossible at n=2 since `|C|<=10` gives 48.4<49 (MILP also infeasible), and at n=3 it forces `|C|=33`; all 1016 33-code orbits fail weighted domination (best minimum weighted coverage `0.6 < 1`). This does not prove all-KKT SP; it only removes the simplest Delta=0 all-KKT candidate at n<=3. All-KKT SP remains open, and all-KKT ED stays false via L67.
7. **Re-bookkeeping (W6-02 requirement).** The W5 'floor' `.132092123/.104430322` is the value at the 33-code point, whose `m=.0286046395` is now larger than the lowest-m record `p*` (W6_B3: support 87, `m=.0284379906884258`, `Delta=.162790202898`, `q_x=.705606523`, `L2=.116232510`). The earlier 'B record' `.158914260/.115289565` is likewise no longer lowest-m. The all-KKT scan floor `.128528875/.096269336` (L67) is a KKT-scan number, never an Argmin floor. Conditional on the current lowest-m-of-record candidates (table §4), the minimum `Delta` record is `.162790` at n=3 (p*) and n=6 (p*⊗p*), minimum `L2=.116232510`, minimum `q_x=.497880565` at n=6. These are **records, not certificates**, and no record is an all-n SP bound. SP/ED remain OPEN.

---

## 1. Definitions and bookkeeping rules

Let `W_1=I+s A(C_7)`, `W=W_1^{tensor n}`, `m_n(s)=min_{p in Delta} p^T W p`. For any probability p write

```
H=H(p)=-sum_x p_x ln p_x,      m=p^T W p,
Delta_n(s;p) = (H(p)+ln m)/n,   q_x = ||p||_2^2 / m,   eta=1-q_x=p^T(W-I)p/m,
L2 = -(1/n) ln q_x,             D_n(s) := min_{p in Argmin m_n(s)} Delta_n(s;p).
```

SP is: exists s0 in (u1,3/5) and c>0 with `D_n(s0)>=c` for all n. ED(s0,c) is: for all n and all `p in Argmin m_n(s0)`, `q_x<=e^{-cn}`; ED => SP via `Delta>=(1/n)(-ln q_x)>=c` (the diagonal chain). Whenever p is a KKT point on support S with `(Wp)_x=m` on S, `a_x=1-p_x/m=((W-I)p)_x/m in [0,1]`, `eta=sum p_x a_x` and `n Delta = sum_x p_x[-ln(1-a_x)]`; these identities are unchanged from W4/W5 and re-used only as checks.

**Bookkeeping distinction used in this memo.** (a) value at a specified recorded point; (b) minimum over a recorded candidate list ('lowest-m record'); (c) minimum over numerically found KKT points ('all-KKT scan floor'); (d) certified all-n statement about the true Argmin. Only (d) is SP. Every table below is (a), (b) or (c); none is (d). We do not call any record floor an Argmin theorem. `m_3(.60)` and `m_n(.60)` for n>=3 are not certified global values; `p*` below is only the lowest-m record of W6_B3.

---

## 2. The u1 optimal face and its entropy problem

### 2.1 Exact spectral decomposition (all n)

With `u1 = 1/(2cos(pi/7))` and `theta = 7cos(pi/7)/(1+cos(pi/7)) = 3.317667207394096`, numerically verified eigenvalues of `W_1(u1)`:

| eigenvalue of W_1(u1) | value | multiplicity |
|---|---:|---:|
| `1+2u1 = 7/theta` | 2.109916264174742 | 1 |
| `1+2u1 cos(2pi/7)` | 1.69202147 | 2 |
| `1+2u1 cos(4pi/7)` | 0.753020396 | 2 |
| `1+2u1 cos(6pi/7)` | 0 (numerically ~1e-16) | 2 |

Let `Pi_0=J/7` and `R=W_1(u1)-(7/theta)Pi_0`. The eigenvalues of R are `{1.69202147^2, 0.753020396^2, 0^2, 0}`, so R>=0. Expanding

```
W_1(u1)^{tensor n} = ((7/theta) Pi_0 + R)^{tensor n}
                   = theta^{-n} J^{tensor n} + sum over tensors with >=1 R factor (all PSD).
```

Hence `A_n := W_1(u1)^{tensor n} - theta^{-n} J^{tensor n} >= 0` for every n. Therefore `p^T W p >= theta^{-n}(sum p)^2 = theta^{-n}` for all p in Delta; the uniform law attains it, so **`m_n(u1)=theta^{-n}` for all n**. Since `A_n>=0`, `p^T A_n p=0` iff `A_n p=0`, and

```
M_n := Argmin_{p in Delta} p^T W p = Delta ∩ ker(A_n).
```

The eigenvalues of `A_n` are all tensor products of the W_1 eigenvalues with only the all-`7/theta` value replaced by 0. The number of positive eigenvalues is `5^n - 1` (all products over the 5-dimensional positive eigenspace except the top), so

```
dim M_n = 7^n - 5^n + 1        (n=1: 3, n=2: 25, n=3: 219; verified).
```

Equivalently, the linear constraints defining M_n are that p is orthogonal to every tensor product of range(W_1) vectors except the all-ones direction. Numerically checked on the stored grid: `m_n(u1)=theta^{-n}` to <=4.0e-16 for n=1..4; `A_2` has min eigenvalue -9.4e-16 and `max|A_2 p2|=4.3e-16`; `p2 in M_2`. This exact face structure is the main new structural handle this wave; it is an exact property of the endpoint only.

### 2.2 Entropy minimisation over M_n at u1 (numerical)

For p in M_n, `Delta_n(u1;p)=(H(p)-n ln theta)/n`, so the SP-type quantity at u1 is `D_n(u1)=min_{p in M_n}H(p)/n - ln theta`. We minimised H over the polytope M_n by random-LP vertex sampling (a concave function attains its minimum at a vertex) and by linearised descent (solve the LP with objective `grad H = ln p + 1` and move while H decreases).

| n | method | best H found | Delta | identification |
|---:|---|---:|---:|---|
| 1 | exact LP vertex enumeration: 7 vertices | 1.527637784795 | .328375897 | all 7 cyclic shifts of p1 |
| 2 | 4000 random LP vertices; descent from p2 and p1⊗p1 | 2.846534263141339 | .224005244 | a coordinatewise cyclic shift (4,2) of stored p2 (H diff 4.4e-15) |
| 3 | 4000 random LP vertices (min 4.434011773); descent from p1⊗p2 and p3 | 4.374172047937 | .258795462 | p1⊗p2 (at u1 the grid p3 equals p1⊗p2) |

At n=2 the 4000-sample minimum equals `H(p2_0.554958)` to 4.4e-15 (the matching vertex is a symmetry copy; the hit occurred at sample 1190). Note this corrects the Phase-3 red-team sample statement 'H in [2.916,3.100] among 300 LP vertices' — the sample simply missed the p2 vertex. At n=3 the known product p1⊗p2 has H 4.374172048, which random sampling did not hit; LP descent from p1⊗p2 and from stored p3 stops immediately. These are numerical searches on a polytope; they do not prove a minimum.

**Endpoint entropy-floor conjecture (NUMERICAL, all-n).** The pattern is consistent with the product minimisers p1 (n=1), p2 (n=2) and their tensor powers: for even n the candidate is `p2^{⊗n/2}` with `Delta=.224005244`; for odd n `p1⊗p2^{(n-1)/2}` with `Delta=(Delta_1+(n-1)Delta_2)/n=.224005244+.104370653/n`. Equivalently `D_n(u1) >= .224005244` for all n. This is strictly a conjecture at the excluded endpoint; no proof.

### 2.3 Why the endpoint does not transfer to the SP window

1. `u1` is not in `(u1,3/5)`, and `Delta_2` falls from `.224005244` at u1 to `.215676` (.56), `.197340` (.58), `.181535` (.60). So even a proved u1 floor would not by itself imply a floor at a window point; there is no monotonicity or uniform continuity in n.
2. For any s>u1 the zero eigenvalue of W_1 becomes negative: at .60 the W_1 eigenvalues are {2.2, 1.748188², .73297², -.081163²}, and the PSD lower bound `W^{tensor n} - theta^{-n}J^{tensor n} >= 0` fails. There is no obvious PSD surrogate in the window (this is the known `lambda_min<0` obstruction of W4_SP §5.5).
3. A chain-rule induction from n=1 to n fails too: at u1 a one-coordinate marginal of p2 lies in the M_1 polygon (`max R0 moment 9.8e-16`, H(mu)=1.932112) but the conditionals `p(·|X_i=a)` are not in M_1 (`R0` moment max .2348-.3699 >0); so `H(p)=H(mu)+E H(conditional)` cannot use the endpoint face structure for the conditionals. Also `M_1` has 7 vertices (all shifts of p1), while the marginal of p2 is an interior point of M_1 (H 1.932>1.528).

---

## 3. Elementary global-minimality consequences

**Proposition (marginal collision bound).** Let p be a global minimiser of `p^T W_s^{tensor n} p` on Delta, A a coordinate subset of size k, and `p_A` its marginal. Then

```
||p_A||_2^2 <= m_n(s)/m_{n-k}(s)      (m_0 := 1).
```

*Proof.* Write `W=W_A⊗W_{A^c}` (tensor factors across the split) and condition on `X_A=x_A`: let `q_{x_A}=p(·|X_A=x_A)` (for p_A(x_A)>0). Then `m_n = sum_{x_A,y_A} W_A(x_A,y_A) p_A(x_A)p_A(y_A) q_{x_A}^T W_{A^c} q_{y_A}`. For `x_A=y_A`, `q_{x_A}^T W_{A^c}q_{x_A} >= m_{n-k}(s)` (feasible law on the complement); for x_A != y_A, `W_A>=0` entrywise and the conditional energies are >=0 because all entries of `W_{A^c}` are nonnegative. Hence `m_n >= m_{n-k} sum_{x_A} p_A(x_A)^2`. QED.

**Corollary (conditional energy).** Every conditional law with positive marginal mass has energy `>=m_{n-k}(s)` (used in the proof). Both are exact and previously not recorded. Numerical checks: 33-code at .60: k=1 collision .14527200 <= bound .30672891; k=2 .03987978 <= .09319576; k=3 .02091105 <= .02860464. p2 at .60: k=1 .14833267 <= .30383755; k=2 .07025084 <= .09325707. p1: k=1 .23634938 <= .30693069.

These bounds are too weak to prove any positive all-n entropy floor. Rényi monotonicity only gives `H(p) >= H(p_A) >= -ln ||p_A||_2^2 >= ln(m_{n-k}/m_n)`, which for k=n is `H >= -ln m_n >= n ln theta` (the already-known `Delta>=0`), and for any k<n is weaker. For example the k=1 bound on the 33-code leaves a factor >2 slack. No further global-minimality inequality was obtained.

---

## 4. Competitor/exchange screen; other attempts

### 4.1 Battery of explicit transforms (negative)

On p = L67 (the W5 all-KKT ED(60,.10) violator), 33-code, B, p2, p1 we evaluated the energy ratio `q^T W q / m` of 22 transforms: best conditioning on a coordinate slice; dropping a coordinate (marginal); product of one-site marginals; power tilts `p^alpha`, alpha in {0.5,0.7,0.8,0.9,1.1,1.2,1.5,2.0}; top-k truncations k in {5,10,20,30,50,100,150,200}; full coordinatewise cyclic symmetrisation; the Gibbs-Y law `q_y = p_y (Wp)_y/m`; and a 1% mixture with a delta at argmax(Wp). **No transform lowered the energy on any point.** Highlights:

| transform (best over its family) | L67 | 33-code | B | p2 | p1 |
|---|---:|---:|---:|---:|---:|
| product of marginals | 1.08709 | 1.08310 | 1.08289 | 1.05667 | 1.00000 |
| power tilt (best alpha) | 1.000943 | 1.000764 | 1.001340 | 1.000607 | 1.000833 |
| top-k truncation (best k) | 1.005552 | 1.007008 | 1.021662 | 1.000000 | 1.000000 |
| best coordinate slice | 4.58061 | 4.73402 | 4.76499 | 4.92043 | 3.25807 |
| drop-one marginal | 3.37609 | 3.38634 | 3.42816 | 3.36611 | 3.25807 |
| cyclic symmetrisation | 1.08972 | 1.08527 | 1.09161 | 1.05917 | 1.02396 |
| Gibbs-Y law | 1.000000 | 1.000000 | 1.000000 | 1.000000 | 1.000000 |
| 1% delta mixture | 1.008267 | 1.009684 | 1.008776 | 1.004329 | 1.001886 |

The fact that even L67 has no lowering by these natural transforms confirms that a valid ED proof must use a genuinely global/exchange inequality, not a pointwise transform of these types. No explicit competitor/exchange map was found.

### 4.2 All-KKT SP: the Delta=0 independent-set test

Uniform on an independent set C has `m=1/|C|` (diagonal 1, off-support W zero on C) and Delta=0 exactly. It is a KKT point at s=.60 iff `(W1_C)_y >= 1` for all y (the on-support values are 1/|C|). Summing over all y gives the necessary condition `|C|(1+2s)^n >= 7^n`. At n=2 this reads `|C| >= 49/4.84 = 10.12`; since alpha_2=10, no such set exists (and the MILP over 49 binaries is infeasible). At n=3 it forces |C|=33; we tested all 1016 Aut(C7^3)-orbits of 33-codes in `search/upper/c7_cube_33_orbits.txt` for weighted domination: none satisfies it (best minimum outside weighted coverage is 0.6<1, so W1_C>=1 fails). Hence there is no Delta=0 uniform-independent-set KKT witness at n<=3. This is only a negative search: all-KKT SP is not refuted (and all-KKT ED is already false).

### 4.3 Other screened routes (unchanged from W4/W5)

No attempt is made to revive the concave-G composition template (killed W3), the tensorization submultiplicativity (false, 33-code vs product), the marginal-product control (fails by factor 7.26, W5), or the linear eta/n route (O(1/n) only, W4). The u1 PSD expansion is the only all-n structure found in this wave; it lives at the excluded endpoint. Cross-wave note: W6_C1's exact rational local KKT point with C1<0 again shows local KKT can be pathological; it is not a global minimiser and does not affect SP/ED.

---

## 5. ED diagnostics and floors

### 5.1 New n=4, s=.56 scan (NUMERICAL)

Protocol: FISTA on p^TWp, step `1/(2 lambda_max(W)^4)` (exact simplex projection), 20,000 iterations, 120 starts = 3 known product starts (p2⊗p2, p1⊗p2⊗p1, p4 grid) plus 117 from Dirichlet(1), Dirichlet(.05), sparse random supports (200-1600), mixtures and lognormal; 16 worker processes on wick. Result: max `q_x = .4998918578255` at known `p2(.56)⊗p2(.56)` (support 441, `m=.0083106922`, `Delta=.215675552477`, `L2=.173340872`); all top 8 starts are this product. Threshold `e^{-0.68}=.506616992366`; **ratio .98672, zero violators**; min `Delta=.215675552477`.

### 5.2 ED candidate ratio audit (NUMERICAL; W5 numbers + new n=4 row)

| n | s=.56 max q_x (record) | e^{-.17n} | ratio | s=.60 max q_x (record) | e^{-.10n} | ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | .707030 (p2) | .711770 | .9934 | .753303 (p2) | .818731 | .9201 |
| 3 | .582110 (W4 scan) | .600496 | .9694 | .731037 (33-code) | .740818 | .9868 |
| 4 | .4998919 (new scan) | .506617 | .9867 | .581937 (W5 scan) | .670320 | .8681 |
| 5 | .419016 (p2⊗p73) | .427415 | .9803 | .564342 (L67⊗p2) | .606531 | .9304 |
| 6 | .353439 (p2³) | .360595 | .9802 | .534415 (33-code²) | .548812 | .9738 |

(s=.60 rows re-quoted from W5_SP §4; the n=3 .60 all-KKT max .749156 (L67) is excluded because it is not an Argmin candidate.) No violation of either ED candidate was found. The .60 row n=4 is from W5's 100-start scan; n=2-6 .56 rows from W5 except the new n=4. Ratios near 1 make clear that a proof of ED with these constants would be near-sharp; and ED itself remains strictly stronger than SP.

---

## 6. Re-bookkeeping of floors (after W5 and W6_B3)

### 6.1 The three distinct kinds of 'floor'

| kind | value at s=.60 | source | valid meaning |
|---|---|---|---|
| all-KKT scan floor | Delta=.128528874954, L2=.096269335593, q_x=.749156024 | L67 (n=3, support 67), W4/W5 scan | min over numerically found KKT points; **not Argmin**; all-KKT ED(.60,.10) FALSE |
| 33-code branch diagnostic | Delta=.132092122952, L2=.104430321605, q_x=.731037176 | n=3 support 66, m=.028604639495 | value at one recorded point; **not lowest-m** (m larger than p*), no Argmin status |
| W5 B point | Delta=.158914260377, L2=.115289565448, q_x=.707605392 | n=3 support 85, m=.0284386208659826 | value at a KKT point; superseded as lowest-m record by W6_B3 p* |
| W6_B3 p* (new record) | Delta=.162790202898, L2=.116232510099, q_x=.705606523 | n=3 support 87, m=.0284379906884258 | lowest-m exact rational KKT record at write time; NOT certified global |
| W6_B3 p*⊗p* (record product) | Delta=.162790202898, L2=.116232510099, q_x=.497880565 | n=6 support 7569, m=.000808719314 | product of records; not certified global |

Only the last two rows use the new W6_B3 point; its exact rational data (support/weights) was read from W6_B3 §2.1. We recomputed its SP diagonal statistics from that data: H=4.048399936, m=0.02843799068842578, Delta=.1627902028983918, qx=.7056065225907115, eta=.2943934774092885, L2=.1162325100992754.

### 6.2 Lowest-m-of-record candidate per n (conditional; NOT global certificates)

| n | lowest-m record candidate | m | Delta | q_x | L2 |
|---:|---|---:|---:|---:|---:|
| 1 | p1 | .306930693069 | .330530804066 | .770041520281 | .261310843145 |
| 2 | p2 | .093257070168 | .181535178115 | .753303129708 | .141643784748 |
| 3 | p* (W6_B3, support 87) | .028437990688 | .162790202898 | .705606522591 | .116232510099 |
| 4 | p2⊗p2 | .008696881136 | .181535178115 | .567465605228 | .141643784748 |
| 5 | p2⊗p* | .002652043693 | .170288192985 | .531535601810 | .126397019959 |
| 6 | p*⊗p* | .000808719314 | .162790202898 | .497880564723 | .116232510099 |

(n=4 row is the W5 record p2²; we did not obtain a lower n=4 record this wave. n=5,6 rows are products of the new W6_B3 p* record; they improve slightly on p2⊗B .002652102462 and B⊗B .000808755157. Delta and q_x multiply/add along products: Delta(p⊗q)=(n_p Delta_p+n_q Delta_q)/(n_p+n_q), q_x(p⊗q)=q_x(p)q_x(q), L2 weighted average.)

**What this table supports.** Under the record assumption (these candidates are global), the worst-case Argmin record values at s=.60 are `min Delta=.162790202898` (n=3 p*, n=6 p*²), `min L2=.116232510099` (same), and `min q_x=.497880565` (n=6). These are records; they are not proofs of `D_n(.60)>=c` for all n. Note especially: the old '.132092123/.104430322 floor' belongs only to the 33-code branch and cannot be called an Argmin floor; the old 'all-KKT floor .128528875/.096269336' is a scan number only.

### 6.3 Status ledger

| item | status after this file | evidence |
|---|---|---|
| ED on Argmin | **OPEN; not refuted** | no Argmin violation; all-KKT ED false via L67 |
| SP (n-uniform entropy floor) | **OPEN; not refuted** | no proof; no Delta<=0 point |
| all-KKT ED(.60,.10) | **FALSE** (unchanged) | L67 n=3; L67² n=6 |
| u1 PSD decomposition / optimal face | **PROVED (algebra)** | §2.1: `W^{⊗n}-theta^{-n}J^{⊗n}>=0`, dim `7^n-5^n+1`; numerical checks |
| u1 endpoint entropy floor conjecture | **NUMERICAL only** | min at p2 powers; c=.224005244; not proved; endpoint excluded from SP window |
| marginal collision bound | **PROVED (algebra)** | §3: `||p_A||²<=m_n/m_{n-k}`; verified numerically |
| competitor/exchange map | **not found** | 22-transform battery all ratios >=1 |
| ED diagnostic n=4 s=.56 | **NUMERICAL, no violation** | max q_x .499891858 < e^{-.68}, ratio .98672 |
| all-KKT SP Delta=0 candidate | **none at n<=3** | independent-set weighted domination; n=2 infeasible, n=3 all 1016 33-code orbits fail |
| record floors | **re-bookkept §6** | records conditional; not Argmin theorems |
| corridor | **unchanged** | no claim |

---

## 7. Reproduction (wick, CPU only)

Transient scripts in `/tmp/w5sp/` (no repo script added). Main ones:

- `u1_struct.py` — W_1(u1) eigenvalues, `m_n(u1)=theta^{-n}` for n=1..4, `A_2 p2` check, kernel dimensions; `u1_face_check.py`, `u1_p2_props.py` — marginal/conditional checks, p2 SVD;
- `u1_minH_random_n2.py` (4000 random LP vertices, min at sample 1190, saved `u1_minH_random_n2.npy`), `u1_randlp_n3_mp.py` (16 processes x 250), `u1_lpdescent.py` (linearised entropy descent), `u1_minH_search.py`;
- `competitors.py` — the 22-transform competitor battery;
- `w6_n4_056.py` — the new n=4, s=.56 120-start FISTA scan (output `/tmp/w5sp/runs/w6_n4_s0.56.json`, log `w6_n4_056.py` run);
- `w6_b3_spstats.py`, `w6_record_products.py` — p* diagonal statistics and the updated product records;
- `code33_all_dom.py`, `code33_weighted.py`, `domkkt_milp.py` (log `domkkt_milp.log`) — the independent-set KKT Delta=0 tests.

All arithmetic was `numpy` double precision except the exact rational p* data quoted from W6_B3. No GPU used. No commit; no corridor claim.

*End of W6_SP (task-55, tree-bba8c42c2ad1a828). No commit. No corridor claim.*
