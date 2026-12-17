# OPERATION C₇ CRASH — Phase 3 · seat `m1-lc` (task-56): log-concavity of m_n(s) and P1 beyond KKT

**Seat:** m1-lc · 2026-12-16 · anchor origin/main `9bdadb2` · wick, CPU only, no commits.  
**Read:** PHASE3_BRIEF; PHASE2_SYNTHESIS; phase2/{entropy-mechanism,proof-architect3,red-team3}; phase1/itgap-proof; Stage-30 `S30_1_COUPLING_LAMBDA.md`; PHASE1_SYNTHESIS.  
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.  
**Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted]. Scripts are in `/tmp/m1lc/` on wick (ephemeral); no repo files other than this README.

## 0. One screen

1. **[Proved] Exact envelope–response identity (factor 2 fixed).** With W=W_s^{⊗n}, p a minimiser, S=supp p,
   q(x,y)=p_x p_y W_xy/m, a(x,y)=d_H(x,y)=#{i: x_i∼y_i}, μ=E_q a, h(x)=E_q[a|X=x], u=h−μ, and
   K_xy=p_y W_xy/m the reversible Markov kernel on S (stationary p), T={f: E_p f=0}:
   **(log m_n)″ = [ Var_q(a) − E_q(a) − 2⟨u,(K|_T)^{-1}u⟩_p ] / s².**  Equivalently (log m_n)″=(Var−E)/s² − 2gᵀM_Tg/m with g=(m/s)u, M_T=(W_S|_T)^{-1}.
   Finite differences match the factor 2 to 1e−7; the brief's factor-free form is correct if H denotes the tangent Hessian 2(W_S|_T) (an unconstrained W_S^{-1} is not the same object).
2. **[Reduction]** At any strict local minimiser K|_T is positive (SONC gives K|_T⪰0) and ≤I (reversible stochastic), so K^{-1}|_T⪰I and ⟨u,K^{-1}u⟩≥Var_p(h). Hence LC follows from the matrix-free **sufficient inequality**
   **Θ_n(s) := 2 Var_p(h) − (Var_q(a) − E_q(a)) ≥ 0.**  At n=2: Θ∈[.165,.175] on the two rational phases (margin 11–17×); verified on a 200-pt grid.
3. **[Proved] n=1 LC for every graph** (m₁=inf_p[‖p‖²+s pᵀAp] concave, positive). n=2 LC = Phase-2 exact Sturm on both rational phases, **conditional on global optimality of the branch** (task-55).  
4. **[Numerical] No LC counterexample:** exhaustive n=2 over all 11 iso classes of 4-vertex graphs; all 34 5-vertex classes at n=2; 11 4-vertex classes at n=3; 30 random 6-vertex graphs at n=2 — zero violations (Phase 2: 64+15+1024 more: zero).
5. **[Proved + Numerical] P1 beyond KKT.** Second-order can never refute P1: W restricted to the product support is a tensor of PD blocks, so the product point is a strict local min *on its face* for every n. Random-start searches n=3,4 (20 starts×4 s), n=5 (7×3), n=6 (4×3): no value below the product value. P1's odd-block law is not exchangeable.
6. **Still open:** LC for all n ⇔ the reduced inequality; the sufficient Θ_n≥0; P1; global optimality of the n=2 branch (task-55). No corridor move.

## 1. The identity: derivation and what enters g, H, Var, E

Let W=W_s^{⊗n}, p a minimiser with support S, m_n=pᵀWp. Since W=(I+sA)^{⊗n}, W_xy=s^{a(x,y)} and
`W'=(a/s)W`, `W''=a(a−1)W/s²`. FOC: (Wp)_x=m on S, ≥m elsewhere.

- Envelope: m'=pᵀW'p=mE/s, E=E_q[a], m'/m=E/s.  
- `g := W'p − m'1 = (m/s)u` on S, u=h−μ (`h_x=(W∘a)p/m`, `u=h−E`).  
- Differentiate FOC: `W p' = −g` on S and 1ᵀp'=0 ⇒ `p' = −M_T g`, M_T=(W_S|_T)^{-1}.  
- `m'' = pᵀW''p − 2 gᵀM_Tg = m E_q[a(a−1)]/s² − 2gᵀM_Tg`  ⇒  `(log m)'' = (Var−E)/s² − 2gᵀM_Tg/m`.  
- Since v=pf (f∈T) gives `vᵀWv = m⟨f,Kf⟩_p` and ⟨u,f⟩_p=uᵀv, `uᵀM_Tu = (1/m)⟨u,K^{-1}u⟩_p`, hence `gᵀM_Tg/m = (1/s²)⟨u,K^{-1}u⟩` and the boxed form follows.  

Everything is explicit: Var=`E_q[a²]−E²`, E=`E_q[a]`, g from `W'p`, H=`W_S` (or `2W_S`), and the response uses the **tangent** inverse M_T (test: gᵀ1=0 but W_S^{-1}g∉T; replacing M_T by W_S^{-1} changes the value).
`q` has conditional law `q(y|x)=p_yW_xy/m` and `E_q[a|X=x]=h(x)`. Because `a=Σ_i a_i`, `h(x)=Σ_i φ_i(x_i)` is a sum of one-coordinate functions (used below).

**Consistency checks (n=1 and n=2, exact-branch data).**  
n=1 at u₁: E=.23411, Var=.17930, VE=Var−E=−.05481, Var_p(h)=.05314, ⟨u,K^{-1}u⟩=.10627 → (log m)''=(−.05481−.21254)/.30798=−.86811 (finite difference −.868106).  
n=2 at u₁: E=.38807, Var=.40429, VE=.01622, Var_p(h)=.09585, ⟨u,K^{-1}u⟩=1.23579 → −7.97250 (finite difference −7.972498).  
n=2 at .60: VE=.01634, Var_p(h)=.09367, ⟨u,K^{-1}u⟩=.66450 → −3.64629 (finite difference −3.646288).  
At n=1, a∈{0,1} so VE=−E²<0: the dispersion term alone already gives LC (and the response is positive).

**n=2 term table** (S21 on [u₁,s*], S20 on [s*,.60]; s*=.5635461759667169; m=pᵀWp; all KKT residuals ≤3e−17):

| s | E | VE=Var−E | Var_p(h) | ⟨u,Ku⟩ | ⟨u,K^{-1}u⟩ | (log m₂)″ | 2Var_p(h)−VE | margin 2Var(h)²/(⟨u,Ku⟩·VE) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5550 | .38807 | +.01622 | .09585 | .03338 | 1.23579 | −7.9725 | .17548 | 33.9 |
| 0.5600 | .36678 | +.01309 | .09215 | .03406 | 1.52741 | −9.6994 | .17122 | 38.1 |
| 0.5800 | .32937 | +.01306 | .09103 | .04067 | .54336 | −3.1916 | .16899 | 31.2 |
| 0.6000 | .29981 | +.01634 | .09367 | .04886 | .66450 | −3.6463 | .17100 | 22.0 |

Reading: at n=2 the **dispersion is positive** (VE>0, fixed-p log-concavity fails, re-confirming Phase 2) but it is **tiny against the susceptibility**: 2⟨u,K^{-1}u⟩=.55–2.47 vs VE=.010–.016 (×34–150). So LC is a *lower bound on the response*, not an upper bound on dispersion. On a 200-pt grid [u₁+.0001,.60], min Θ₂=.16508, max (log m₂)″=−1.7907 (at s=.56356, just right of the cusp; earlier slope-increase figures were finite-difference artefacts).

## 2. The reduction that works: Markov contraction

At a (strict) local minimiser: first-order KKT; second-order necessary condition is `vᵀW_Sv≥0` for all v∈T (1ᵀv=0), i.e. K|_T⪰0. K is reversible w.r.t. p (p_xK_xy=p_yK_yx) and stochastic (Σ_yK_xy=1), so its spectrum is in [0,1]; hence `K^{-1}|_T ⪰ I` and
   `⟨u,K^{-1}u⟩_p ≥ ⟨u,u⟩_p = Var_p(h)`  ⇒  **`Θ_n(s)=2Var_p(h)−(Var_q(a)−E_q(a)) ≥ 0  ⇒  LC`**.
Equivalently: `Ψ_n(s):=Var_q(a)−E_q(a)−2⟨u,K^{-1}u⟩_p = s²(log m_n)″` (LC ⇔ Ψ_n≤0), and `Φ_n:=−Ψ_n ≥ Θ_n` (since ⟨u,K^{-1}u⟩≥Var_p(h)); so Θ_n≥0 is the sufficient/reduced target.
At n=2 both signatures hold: K has spectrum [.0112,1] at u₁ and [.0025,1] at .60 (min over 200-pt grid .00056>0), and Θ₂∈[.165,.175]. At n=1: VE<0 so Θ₁>0 trivially; K spectrum [.0427,1] at u₁, [.0113,1] at .60.
Also `Θ_n(2k)=kΘ₂`, `Θ_n(2k+1)=Θ₁+kΘ₂` whenever P1 holds (all quantities are additive over blocks): e.g. Θ₅(u₁)=.16108+2(.17548)=.51204, Θ₅(.60)=.50795.

**What fails (matrix-inequality attempts, all checked on n=2).**
- **No global convexity:** W_s is indefinite for s>u₁: λ_min(W_s)=1+2s cos(6π/7)<0 (at .6: −.0812), so p↦pᵀW^{⊗n}p is not convex; only the local SONC (W_S on T) is available.
- **Naive Hessian bound fails:** gᵀM_Tg≤‖g‖²/λ_min(W_S|_T) gives 1.25 at u₁ vs the needed .0275 (45× too weak) — vector-norm overestimates.
- **Spectral-gap bound fails:** K has eigenvalue 1 with multiplicity 3 (the n=2 support has 3 components at .58: sizes 6,6,8) and its largest eigenvalue below 1 is .9898; no uniform gap (the component-mean part of u carries 24–35% of Var_p(h)).
- **Coordinate test subspace fails:** max over v in span{1_{x_i=t}} (i=1,2) gives response .017–.036, below the needed .0275–.0315 after s≈.565.
- **Wrong test vector:** using v=h−μ (instead of v=p·(h−μ)) gives a negative lower bound for the response (the operator is K in the p-inner product; v=pf).
- **Cauchy–Schwarz:** ⟨u,K^{-1}u⟩≥Var_p(h)²/⟨u,Ku⟩ gives the same conclusion (margin (2Var(h)²/⟨u,Ku⟩)/VE = 22–38×, last table column); the Markov bound is simpler and stronger numerically.
- **Not a universal p inequality:** 2Var_p(h)≥VE fails for arbitrary p at n=2 (Dirichlet 1/2000, sparse 401/2000) but held at all random KKT local minima found from 40 starts per s (40/34/38 KKT points at u₁/.58/.60; min Θ .0999 at .60). So KKT/SONC is essential.

## 3. What is proved about n=1, n=2

- **[Proved, every graph, n=1]** m₁(s)=min_{p∈Δ} [‖p‖²+s pᵀAp] is the infimum of affine functions of s with positive values ⇒ concave and positive ⇒ log-concave. (Also VE<0 directly.)
- **[Proved on the n=2 branch; global optimality conditional (task-55)]** the rational two-phase minimiser (S21→S20 at s*) gives (log m₂)″<0 by Phase-2 SymPy/Sturm. This seat adds: the proof can be routed through Θ₂≥0 (rational in s; numeric margin ≥.165), and the identity closes numerically to 1e−7. The exact Sturm for Θ₂ was attempted but not completed (symbolic elimination of Var_p(h) was too slow); the Sturm for (log m₂)″ already exists.
- **The remaining global-optimality gap for n=2 is separate (task-55); n≥3 global optimality is not claimed here.**

## 4. Counterexample search for LC (no violation found)

| test | method | result |
|---|---|---|
| n=1, all graphs | proof (§3) | LC [Proved] |
| n=2, all 11 iso classes of 4-vertex graphs | exhaustive global m₂ (all 2^16 supports, exact KKT check), 9-pt s-grid | 0 violations |
| n=2, all 34 iso classes of 5-vertex graphs | FISTA multistart (prev+uniform+4 Dirichlet), 9-pt grid | 0 violations |
| n=3, all 11 4-vertex classes | FISTA (4 starts), 9-pt grid | 0 violations |
| n=2, 30 random 6-vertex graphs | FISTA (5 starts), 9-pt grid | 0 violations |
| Phase 2: 64 labelled 4-vertex, 15 random 5-vertex (n=2); 1024 5-vertex (n=1) | reported | 0 violations |

Exhaustive m₂ used: for each support S, m_S=1/(1ᵀW_S^{-1}1); accept iff W_S^{-1}1>0 and Wp≥m_S; min over all S is the global min. (For 4-vertex graphs this is exact; 5/6-vertex tests are local-min heuristics but found no value below the best known branch.)  
Caveat: FISTA multistart is not a certificate; a negative result means only 'no counterexample found'. LC for general graphs remains a [Conjecture].

## 5. P1 (block saturation) beyond KKT

P1: m_n(s)=m₁(s)^{n mod 2} m₂(s)^{⌊n/2⌋} on [u₁,.60], minimiser p₁^{n mod 2}⊗p₂^{⌊n/2⌋}.

1. **[Proved] second-order is vacuous for P1.** λ_min(W_{S1})∈[.029,.102], λ_min(W_{S2})∈[.096,.128] over the window (both PD). The product support S^{⊗} has W|_{S^{⊗}}=tensor of PD blocks ⇒ PD; hence 2W is PD on the whole face ⇒ the product KKT point is the **unique strict local min on its face** and no second-order/K1-local test can refute P1 at any n. (This also makes the 'exact Hessian PSD at n=3,4,6' findings automatic.)  
2. **Random-start global searches (no value below product):** n=3: 20 starts (product, uniform, 12 Dirichlet, 6 sparse) × s∈{u₁,.56,.58,.60}; n=4 same; n=5: 7 starts × 3 s; n=6: 4 starts × 3 s. Best−m_product ∈ {0,±1e−16}.  
3. **KKT at n=3 confirmed independently:** p₁⊗p₂ KKT residual ≤7e−18 at .58/.60 (p₁=5-support minimiser; p₂=20/21-support).  
4. **P1's odd-block law is not exchangeable:** at s=.58 the marginal of p₂ has W₁-value .30836 > m₁=.30454, so it is *not* an n=1 minimiser (at u₁ it is, value equal). p₁⊗p₂ is a KKT point of C₇³ anyway; coordinate permutations give distinct minimisers.  
5. **P1 is C₇-specific:** for K₂,K₃,P₃,K₄,C₄,K₁₃,K₁₄,P₄,C₅,K₂₃,C₄+edge (sampled s) m₂=m₁²; also a 9-point sampled scan of all 11 four-vertex graphs found m₂≥m₁² (no dimer advantage). C₇ has m₂<m₁² (at .60: .093257 vs .094206, ratio .9899). So block saturation is not an obvious general graph law.  
6. **[Known] P1 fails at s=.62** (Phase 1). Restricting to [u₁,.60] is essential; the bound is only used there.

## 6. The exact reduced inequality and the first falsifiable test

**Reduced inequality (equivalent to LC of m_n at s):**
   `Φ_n(s) := 2⟨u,(K|_T)^{-1}u⟩_p − (Var_q(a) − E_q(a)) ≥ 0`  (all terms explicit in p,s; rational on a fixed support).  Equivalently Ψ_n:=−Φ_n=s²(log m_n)″≤0.
**Sufficient (and the object we could actually prove at n=2 via a matrix inequality):**
   `Θ_n(s) := 2 Var_p(h) − (Var_q(a)−E_q(a)) ≥ 0`  (follows: K|_T∈(0,1] ⇒ ⟨u,K^{-1}u⟩≥Var_p(h)).
Both are additive over blocks under P1: Ψ_{2k}=kΨ₂, Θ_{2k}=kΘ₂, etc. (verified to 1e−13 at n=3; block n=5 via sums).

**First falsifiable test (T-LC-5).** At n=5 (16807 states), s∈{u₁,.56,.58,.60}, take any KKT/local minimiser p and evaluate Ψ₅ and Θ₅ by tensor contractions (`q` never formed densely: h, K u via W^{⊗5} applications). Predictions under P1 (verified by block sums):
| s | Ψ₁ | Ψ₂ | Ψ₅=Ψ₁+2Ψ₂ | Θ₁ | Θ₂ | Θ₅=Θ₁+2Θ₂ |
|---:|---:|---:|---:|---:|---:|---:|
| u₁ | −.26735 | −2.45536 | −5.17807 | .16108 | .17548 | .51204 |
| .60 | −.30504 | −1.31266 | −2.93037 | .16595 | .17100 | .50795 |

A **non-product** n=5 KKT point with Ψ₅>0 would refute LC; with Θ₅<0 refute only the sufficient route. Our 7-start search found none (best = product value both s). Exact n=2 Sturm-type check of Θ₂, and a proof of Θ_n≥0 for all KKT minimisers, are the next algebraic steps.

## 7. Honest negatives / open

- No proof of LC for all n; no proof of P1; no proof of 2Var_p(h)≥VE from KKT (only [Numerical]/[Conjecture]).
- Global optimality of the n=2 rational branch is **not** certified here (DNN failed, t*=2.405e−3; task-55). Everything labelled 'n=2 LC' is conditional on it.
- Exact Sturm for Θ₂ not completed; the numeric grid (200 pts) plus the exact Sturm for (log m₂)″ are what exist.
- Spectral-gap, λ_min, coordinate-subspace and naive test-vector bounds all fail quantitatively (numbers in §2); no convexity proof is available (W_s indefinite).
- No corridor move: the chain still needs the two named open obligations (P1 or Θ_n all n; and the finite n=2 certificate).

## 8. Repro (ephemeral, wick `/tmp/m1lc/`)

- `probe2.py` — identity vs finite differences (n=1,2). `probe7.py` — (log m₂)″ near s* (max −1.7907).
- `probe13.py` — exhaustive 4-vertex n=2; `probe14.py` — all 5-vertex n=2 + 4-vertex n=3; `probe22.py` — 6-vertex random, m₂ vs m₁².
- `probe10.py` — n=3 product KKT; `probe11.py`,`probe11b.py`,`probe12.py` — P1 random-start searches.
- `probe16.py`,`probe24.py`,`table.py` — n=1,2 term tables (correct K orientation: K_xy=p_yW_xy/m); `probe18.py` — additivity at n=3,5; `probe21.py` — 40 random KKT points per s.
- `probe19.py` — aborted SymPy attempt at Θ₂ Sturm (log in `/tmp/m1lc/probe19.log`).

**Bottom line for the lead:** LC is now reduced to the single explicit inequality Ψ_n≥0 (equivalently Θ_n≥0 at local minima), the identity is exact and verified, n=1 is proved, n=2 is exact on the rational branch, no counterexample was found in exhaustive small-graph scans, and P1's second-order tests are *automatic* (so P1 must be attacked globally). No corridor move.
