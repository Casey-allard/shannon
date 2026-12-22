# W3 Phase-35 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-174, tree-6be26c8968d658d3). **Scope:** only `runs/phase35/pod_s_spectral/w3_finite_state_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Finite-state abstraction formalized

For uniform K⊥: D=D_n∩K⊥, weights w(d)=u1^{a(d)}. At prefix u, conditional next-symbol probability \(P_i(σ|u)=W_{u,σ}/W_u\), where W_{u,σ} are integer polynomials in u1; \(C_i(u)=Σ_σ P_i(σ|u)^2\), Y=−lnC. Since d_i∈{−1,0,1}, support S_i(u)⊆{−1,0,1}, size≤3. Up to translation/reflection only **4 centered support types**: size1{0}; size2 adjacent center+end; size2 distance2 endpoints; size3 full triple.

A state must include both support type and normalized probability vector (sibling weight ratios), not only support type. Baseline n9 D39 trie:
- prefix states/level **[1,3,7,11,23,23,39,39,39]**;
- max support3 at levels1–4,6; size1 deterministic at5,7–9;
- unique C values/level **[1,2,3,3,1,3,1,1,1]**; up to3 distinct collisions per level even at fixed support pattern;
- state totals: full triple9, adjacent size2 12, distance2 size2 8, size1 156.
- level examples: level2 full1/mass.793, distance2 two/.207; level3 full1/.7285,size1 four/.1002,adjacent2/.1713; level4 full1/.536,adjacent4/.2993,distance2 six/.1646; level6 full5/.7542,size1 12/.1002,adjacent6/.1456.

**Finiteness per n only:** weights are integer polynomials in u1 degree≤suffix m, coeff sum≤#D≤3^m; finite set for fixed n (crude ≤(3^m+1)^{m+1} polys, prefix nodes≤min(3^i,7^rank)), but unbounded across n → no uniform finite automaton. Product K_n⊕K_m makes D product and states/pairs multiply; rank1/shear extensions D_{n+3}(φ)={(d_n,d_3):d_3·L=0,d_n+φ^T d_3∈K_n⊥} depend on φ (7^10 distinct shears at n18 for dim5 K15), producing crystal-dependent new states. Known supports range from5 (p1) through21,49,125,105,2401,16807 to117649 (n9 crystal),7^8 (n12),7^12 (n18).

## 2. KKT support-stratification

P_n faces indexed by active zero coordinates/support subset; potential strata up to2^{7^n}; observed supports span5..7^12. KKT active sets do not fix conditional probabilities/C_i: same support type can be deterministic (C=1,gap0) or uniform3 (C=1/3,gap ln3); baseline has up to3 distinct C per level. Local KKT per face cannot globally bound barG class masses/moments or target/RJ; global positivity needs all strata plus quantitative probability/moment bounds. Thus KKT+support-type stratification is a **barrier**, not a proof.

## 3. Can DP certify uniform per-level gap/barG?

- Fixed n: in principle enumerate reachable subtree weight-polynomial states across all hitting K and DP worst-case barG/R2; finite but enormous and crystal-set-dependent (n6 already4228 hitting signed multisets; n9 dim3 far more). No tractable implementation/bound established.
- All n: coefficients≤3^m grow; product states multiply; shears add φ-dependent states; no finite quotient/invariant state set. Support-type count is constant (4) only for subsets, not probabilities.
- barG/G3 values (.027110716433/.027085087272 at n9) depend on actual class masses and conditional μ_s,v_s; support types alone cannot give them. n9 R2=.00629 is crystal-specific near-cancellation (RJ=−.020823+gap .027113). Deterministic size1 branches have zero gap, so support-only worst case lacks any positive c n.

## 4. Candidate route / limits

1. Fixed-n canonicalized state-DP (symmetry quotient) at best certifies one n; not all-n.
2. Universal route needs small set of state inequalities (mass-weighted gap/variance/skew lower bounds tied to global target/RJ), valid for all reachable weight polynomials; none known.
3. G3/barG/higher-moment envelopes close n9 crystal but are crystal-specific; no uniform moment/support bounds.
4. Obstructions: deterministic branches zero gap; product repeated blocks; shears generate new coupled states; KKT strata exponential. Therefore finite-state/KKT stratification alone does **not** yield all-n R2≥c n or Rphi≥c n.

## Files

- `scripts/01_finite_state.py` → `outputs/01_finite_state.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Analysis:** 4 centered support types; baseline states/level [1,3,7,11,23,23,39,39,39], unique C counts [1,2,3,3,1,3,1,1,1]; probability/C patterns vary; finite state only per n with exponential growth; products multiply and shears add states; KKT strata exponential and do not determine probabilities. **No all-n finite-state/KKT certificate:** support-type abstraction loses mass/moment information; barG/G3 crystal-specific; no uniform bound. Candidate fixed-n DP exists conceptually but no tractable all-n argument. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
