# p102-w2 — B=n30new factorized all-ℓ search + partial proof analysis

**Scope:** Phase102 Pod E worker w2 (independent n30new). **Recurrence-only, not Theta; corridor unchanged; EOH out of scope.**
Everything written here is under `runs/phase102/pod_e_entropy/members/c7-e-w2/`.
Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Bottom line (honest)

* **No counterexample found** to `P1(ℓ)≤p*` for B=n30new, and **no complete rigorous all-ℓ proof achieved** by this worker.
  Best found value remains **p1 = 0.51019044113344272118…** at coordinate `a=e22` (physical index 22),
  margin to p* = 0.52604754180084351532… is **0.015857100667400794…**.
  Exact Decimal distribution: p0=.48980955886655727882…, p1=.26239184398889338…, p6=.24779859714454931…,
  p±1=.51019044113344272118…, p±2=p±3=0; G21=+0.00030373486906307363…, G12=+0.00181214300723123652…
  (both < δ_A p* = .000313175176… / .001868465768…).
* **F2 factor reduction derived and validated independently**: W30* ≅ F7^13(φ) × F7^6(τ), objective
  `P1(ℓ)=(Z21/Z30)[ Σ_{y∈D9_0} wy q0(φ,τ(y)) + 2 Σ_{y∈D9_1} wy q1(φ,τ(y)) ]`.
  Factorized evaluator matches direct sums over all 355543 D30 rows to ≤3.1e−13 (float64) and exact Decimal for candidates.
* **No BnB proof completed.** Plain full-domain factor BnB is not viable as-is: with a low-weight row basis the determined
  mass needed to prune is only reached around φ-depth 10 (random-prefix simulations; 7^10/2 ≈1.4e8 prefixes at depth 10,
  each requiring an inner max over 7^6=117649 τ). Uniform shifted-q caps + sum constraints would root-prune 104065/117649 τ
  *conditional on unproven heuristic caps*; the caps themselves are search lower bounds, not upper bounds. No claim is made from that.
* **Warning incorporated:** Phase101 w1 `bnb_bad.cpp` called `dfs(1,...)`, fixing t0=0; its n21 "complete" certificate covers only
  a hyperplane (found by w3/w5). This worker does NOT use any Phase101 n21 bound. All statements here are about n30new only.

## 1. Exact F2 structure of n30new (verified)

Data: Phase100 w2 `D_n30new.npz` (rows 355543, weight hist), read-only.

* `K30=[[U,K21],[K9,0]]`, y=n9 first (9 cols), x=n21 last (21 cols); `K21 v = t*` with **v = (0,…,0,6 at x-index13) = −e13**
  (physical n30 column 22). D9 has 47 rows: y5=0 → 11 rows (D9_0), y5=+1 → 18 rows (D9_1), y5=−1 → 18 rows (D9_0 symmetric).
* D30 = {(y,x): y∈D9, x∈D21_{y5}}; sizes 11·7721 + 18·7517 + 18·7517 = 355543. `wt(y,x)=wt(y)+wt(x)` exactly.
* `W21=span_F7(D21)` has dim 13, RREF pivots columns 0..12; write x̃=x−y5 v = coeff·B21 with coeff=x̃[0:13].
  `Yproj=span_F7(D9)` has dim 6, RREF pivots columns 0..5; τ(y)=t·y[0:6], t∈F7^6.
* Every ℓ∈W30* has a unique representation `ℓ(y,x)=τ(y)+φ(x̃)`, (φ,τ)∈F7^13×F7^6 ⇒ dim W30* =19.
* Class weights: W0=Σ_{y∈D9_0}u^{wt(y)}=1.4830934715821864, W1=Σ_{y∈D9_1}u^{wt(y)}=0.4664419405168369;
  Z21=Zp=7.832192218161073 (exact identity Σ_{x∈D21}u^{wt x}=Σ_{x∈D21p}u^{wt x}, verified also by w3/w5),
  Z30=W0·Z21+2W1·Zp=18.9223990204113230301….
* Distributions: N0(t)=Σ_{x∈D21}u^{wt x}1[φ(x)=t], N1(t)=Σ_{x̃∈A1}u^{wt(x̃+v)}1[φ(x̃)=t] with A1=D21p−v,
  Q_c(s)=N_c(1−s)+N_c(−1−s), q_c=Q_c/Z21. Then the formula above holds (class −1 contributes the same as class +1 by negation).
* Note the geometric roots in chart F7^13: φ(x̃)=c·x̃[0:13] is the coefficient-chart functional. Physical x-coordinate k has c=B21[:,k].
  Physical y-coordinate j has c=0,t=B9[:,j].

## 2. Validated evaluator / search

`scripts/eval.cpp` (compiled locally, binary not kept) reads `outputs/n30_factor.bin` (format: 3 doubles Z,u,pstar; 4 ints M0,M1,K0,K1; int8 C0[M0][13]; float64 W0[M0]; int8 C1[M1][13]; float64 W1[M1]; int8 Y0[K0][6]; float64 WY0[K0]; int8 Y1[K1][6]; float64 WY1[K1]). It evaluates any (φ,τ) and maximizes over all 7^6 τ exactly by enumeration (≈3.4 ms/call).
`outputs/n30_factor_meta.json` stores B21,B9,v, weights, Z,pstar,theta30; `outputs/basis_info.npz` stores low-weight basis for BnB analysis.

Validation (`scripts/09_validate.py` → `outputs/09_validate.json`): factor formula vs direct D30 rows, max abs diff 3.06e−13 over 8 random (φ,τ) and all 30 physical coordinates; physical best coordinate 22 gives .5101904411334387 (float), exact Decimal .51019044113344272118….

Searches (all fresh seeds `102xxxx`; no stochastic claim is proof):
* Simulated annealing over φ∈F7^13 with exact τ-max: seed1020001, 24 restarts, 1200 iters: best p1=.50068226238931 (consistent with Phase102 w5 audit); no candidate >p*.
* Separate class-part searches (diagnostic): max class-0 contribution ≈.31, class-1 ≈.33 (not a bound).
* Uniform shifted-caps search `qsearch`: empirical lower bounds on M_c(s)=max_φ q_c(φ,s):
  M0(s): s=0 not searched here (Phase101 coord .496853); s=±1 ≥.804384, s=±2 ≥.308684, s=±3 ≥.309578;
  M1(s) for s=0..6 ≥ .540560,.810022,.436437,.615050,.600521,.474134,.877803.
  These are heuristic lower bounds only.
* Single-coordinate steepest ascent (`eval hc`) from physical-coordinate seeds: e22 is a strict single-coordinate local maximum .5101904411334390; other coordinate seeds local maxima .4992834214894589 (x10/physical19), .4930403875933811 (x20), .4914504081797828→.4946717 (x9), .4831099→.4932208 (x18), .4800589 (x7), .4775775→.4950863 (x19). 24 random-restart hillclimbs best .49322080868111806. No value above e22.
* Prefix-BnB feasibility analysis (`scripts/05_basis.py`, `06_prefix_sim.py`, `07_prefix_sim2.py`): with a greedy low-weight row basis of W21, determined class-weighted mass fractions at depth k=1..13 are
  .1419,.1731,.2202,.2670,.2988,.3763,.4464,.5405,.6232,.7082,.8506,.9091,1.0.
  Prefix upper bound `(max_τ g_det(φ_prefix,τ)+remaining mass)/Z`: for 40 random prefixes none prune before k=10; all prune at k=10 (81%) or k=11 (19%) in the improved bound, mean bound at k9 .5534 > p*, at k10 .4924. Exact inner max over τ costs 117649×29 ops per node. This explains why a complete factor BnB was not closed; no arbitrary cap was used to claim a proof.
* Conditional exploratory LP: using the unproven empirical caps M_c(s) plus the exact identities q0(s)=q0(−s), Σ_s q0(s)=Σ_s q1(s)=2, 104065/117649 τ are root-pruned; conditional only, not a proof. Remaining 13584 τ (many with class-0 shift concentrated at s=±1 or class-1 at s=6) would need a joint φ BnB or a tighter proven polytope.

## 3. Exact Decimal results (`scripts/08_exact_decimal.py` → `outputs/08_exact_decimal.json`)

Z30=18.9223990204113230301485…, θ30=1−1/Z30−p*=.421105036531253054195399…

| candidate a (physical n30) | p±1 | p2 | p3 | G21 | G12 |
|---|---:|---:|---:|---:|---:|
| e22 | **.51019044113344272118…** | 0 | 0 | +.00030373486906307363… | +.00181214300723123652… |
| e19 | .49685349459083358648… | 0 | 0 | +.00029579490118985927… | +.00176477157008457358… |
| e3+e19 | .49909365641578207566… | .08843399950403276191… | 0 | −.006684943110491869… | −.006675144448906508… |

All p±1 < p*; all gains < δ_A p*. If `P1≤p*` were proven for all ℓ, then `G_A=δ_A P1−l2_A P2−l3_A P3 ≤ δ_A p*` immediately (losses nonnegative), giving the full gain bound. No rate/fixed-point update/candidate.

## 4. Rigorous vs not rigorous

**Rigorous (verified here):** D30/D9 block sizes and y5 classes; existence of v and decomposition x=x̃+y5 v with x̃∈W21;
unique W30*=F7^13(φ)×F7^6(τ) parametrization (dims 13+6=19); class weight identities and factor formula;
exact Decimal residue distributions/gains of listed candidates; factor-vs-direct numeric validation (float64 ≤3.1e−13).
**Not rigorous:** all-ℓ `P1≤p*` for n30new (open); universal gain bound; the heuristic caps M_c(s); conditional LP counts;
all search maxima.

## 5. Files

Scripts: `01_structure.py`, `02_stats.py`, `03_decompose.py`, `04_export.py`, `05_basis.py`, `06_prefix_sim.py`, `07_prefix_sim2.py`, `08_exact_decimal.py`, `09_validate.py`, `10_paircheck.py`, `eval.cpp`.
Outputs: `n30_factor.bin`, `n30_factor_meta.json`, `structure.npz`, `basis_info.npz`, `08_exact_decimal.json`, `09_validate.json`, `search_tau_1020001.log`, `searchpart0/1.log`, `q_*.log`, `hc_rand_*.log`, `tau_UB.npy`, `tau_all.npy`.
No ELF binaries are retained in outputs (compile `eval.cpp` locally to re-run searches).
