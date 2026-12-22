# Phase100 c7-e-w5 — Independent PTC audit of H_B bounds / counterexamples

**Verdict: PASS WITH MANDATORY SCOPE CORRECTION + two reporting caveats.**
1. **Literal `H_B = max_{a notin rowspace(K_B)} P_B(a.y=0) = 1`** for all three B (`n21`, `n24new`, `n30new`): `D_B` spans only `W = span_F7(D_B)`, strictly smaller than `ker K_B` (deficiencies 1, 2, 1). Functionals in `ann(W)` are not in `rowspace(K_B)` and vanish on all `D_B`, giving `P_0=1 > H_thr`. These are **counterexamples to any unqualified literal `H_B <= H_thr` claim**, not rate counterexamples. Any valid theorem must restrict to **`a|_W != 0`** and split effective rank `rank(U|_W)>=2` vs `U(W) subseteq span(t_A)` (`rank(U|_W)<=1`).
2. **c12 exact value:** `c12 = 1-H_thr12 = delta12/(delta12+loss_min12) = 0.068175732940405814250...`, **not ≈0.068158**. The exact `1-H_thr21` is `0.010540394276585773465...` (brief's `loss_min21=.05588606702368182`); w3's `c21=.010540394276586788662...` uses the slightly smaller loss `.05588606702367638` and is therefore conservative/stronger by ~1.0e-15.
3. **c12 bound status:** w3's completed DFS files prove only `c21` (`outside >= .01054039`), which does **not** imply `outside >= c12=.06817573`. My independent c12 DFS run (n21) did not complete within 90 s; w3's own n21 c12 attempt exceeded 150 s. No c12 result exists in w3 outputs at audit cutoff. **However outer A=n12 cannot beat γ21 even ideally** (ideal/effective lower-bound rates below), so this is not a residual no-beat gap for the A∈{n21,n12} question.
4. **Outer A=n12 ideal exclusion** using exact `R_B(0)` and `R12_min=.5555363850341766`: effective lower-bound rates at p* are
   - B=n21: `0.045471688770740575...` > γ21 by `+0.000396229962`
   - B=n24new: `0.045914020302224724...` > γ21 by `+0.000838561493`
   - B=n30new: `0.045697646162708806...` > γ21 by `+0.000622187354`.

All results remain recurrence-only finite-map bounds; **not Θ(C7)**, no corridor change.

## 1. Independent exact base verification (my own scripts/libs)
Kernels reconstructed from pinned Phase94/95 rows; `D_B` independently built (MITM for n21/n24; exact structural coset decomposition for n30) and matched byte-for-byte as sets against w1/w2 D arrays:

| B | n | rank K | D size | dim W=span(D) | dim ker K | deficiency | Z_B (Decimal, prefix) | exact Rφ(0) match |
|---|---|---|---|---|---|---|---|---|
| n21 | 21 | 7 | 7721 | 13 | 14 | 1 | 7.832192218161070491736... | 79 digits vs pinned |
| n24new | 24 | 8 | 22755 | 14 | 16 | 2 | 10.509473441956600183053... | 79 digits vs pinned |
| n30new | 30 | 10 | 355543 | 19 | 20 | 1 | 18.922399020411323030148... | 79 digits vs pinned |

- Our D set digests: n21 `a2c86ba19b091cc5...`, n24new `3cf2fe205693a47a...` (=Phase95), n30new `e4940adf60cb58d2...` (=Phase95).
- Exact weight enumerators reproduced all three (n21: `1,0,0,2,6,12,20,44,...`; n24new: `1,0,0,2,8,12,26,58,...`; n30new: `1,0,0,4,6,14,30,74,...`), matching w1/w2/w3 JSON.
- Exact Decimal Rφ (prec 80, own `dec_fast`): n21 `0.9468978101681192084...`, n24new `1.0992368116137702827...`, n30new `1.3656332195674500541...`, all 79 digits equal pinned Phase95/97 strings.
- Exact Z mixture identities verified to 120 digits: `Z24=Z21+2u^3 Z_coset`, `Z30=Z11-rows*Z21 + 36*Z_coset`.

## 2. Literal-H_B counterexamples (confirmed independently and from PodV witnesses)
`D_B` is sign-symmetric and spans strict `W`. Witnesses `a∈ann(W)\rowspace(K)`:
- n21 rank W=13, Wperp dim 8, rK=7 ⇒ 1 extra dimension; witness `[0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]`
- n24new dimW=14, Wperp 10, rK=8 ⇒ 2 extra; witness `[6,1,0,0,0,...]`
- n30new dimW=19, Wperp 11, rK=10 ⇒ 1 extra; witness `[0,0,0,0,0,1,0,0,0,0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]`
Each is not in rowspace(K), annihilates all D rows, P0=1. **Do not accept any literal H_B≤H_thr claim.**

## 3. Corrected-domain `H_B^W = max_{a|_W != 0} P(a.y=0)`
- Weight≤2 exhaustive over projective functionals nonzero on W: max `P0 = 0.909081019973524943912...` for all three, attained by weight-2 `a=e_i+e_j`: n21 `(1,6)`, n24new `(4,9)`, n30new `(10,15)`. Weight-1 max `0.745250678962933...` (dual-space coord, e.g. n21 j11).
- w1 `02_hw_search.json` (final corrected): pair_best ≈ `.90908101997354`, hill/ILS/SA all nonzero-W (hill_w/ils_w nonzero) best `.909081019973525`; matches. Earlier transient version showing `hill_best=1.0` with zero vector was the degenerate `a=0` on W and is not accepted as a nonzero-W max.
- w2 `02_H_search.json`: best_H `.9090810199735249/.525/.525` for n21/n24/n30, all best_c nonzero on W, direct full-vector check agrees. Search-only (253/254/259 local solves), consistent.
- **Rigorous upper bound at cutoff (w3 c21 forced DFS):** for every linear `a` with `a|_W != 0`, `outside = P(a.y != 0) >= 0.010540394276586788662...`, hence `H_B^W <= 0.9894596057234132 < H_thr21=0.9894596057234142..` (up to w3's conservative c). w3 outputs proved:
  - n21: nodes 31, closed_rank 16, closed_end 0, pruned 0, proved true
  - n24new: nodes 31, closed_rank 16, closed_end 0, pruned 0, proved true
  - n30new: nodes 31479, closed_rank 15740, closed_end 0, pruned 0, proved true
  Logic audited: `Drep` keeps one representative per ± pair with pair mass `2u^w/Z`; `Drep` spans W rank d; at node budget b=cD−M, any undecided pair with `q>=b` must be zero under outside<cD, added to basis F; rank(F)=d closes branch (a vanishes on W ⇒ a=0); branch nonzero adds q, pruned when M+q≥cD; proved requires `closed_end==0`. Sound.
- Consequence for outer A=n21 hyperplane case: if `U(W) ⊄ span(t_A)` then some β vanishing on t_A gives `a=βU` nonzero on W; rows with a≠0 map outside the line and incur loss ≥ μ21=.055886067; expected gain ≤ δ(1−O)−μO. No-beat condition is `O > Bmax21 = δ(1−p*)/(δ+μ) = 0.00499564577777615...` (rounded-δ variant .0049956457777926). w3's rigorous `O≥.01054039 > Bmax21` gives expected gain < δ p*, so **no rank≥2-on-W hyperplane improvement for outer A=n21**. w3 c21 bound stronger than needed (also gives H_B^W<H_thr21).
- **Effective rank split:** ambient `rank(U)>=2` is insufficient; must require `rank(U|_W)>=2`. If `rank(U|_W)<=1` while `U(W) not subseteq span(t_A)` then hyperplane case still applies with a nonzero on W (if rank1 image not in t_A line, choose β nonzero on image; a=βU nonzero on W). The genuinely separate open case is `U(W)⊆span(t_A)` (includes `rank(U|_W)<=1`, even with ambient rank≥2 via directions outside W): then `Uy=ℓ(y)t_A`; need `P(ℓ∈{±1})≤p*` or outside bound for ℓ∉{0,±1}; PodV reports search-only `P1max` n21 .49685349, n24new .49845663, n30new .51019044 < p*=.52604754, not proven for arbitrary ℓ. My audit does not certify this open gap as closed.

## 4. Thresholds / inequalities (Decimal, exact)
- `H_thr21 = loss21/(delta21+loss21) = 0.989459605723414226534...`
- `H_thr12 = loss12/(delta12+loss12) = 0.931824267059594185749...`
- `c21 = 1-H_thr21 = delta/(delta+loss) = 0.010540394276585773465...`
- `c12 = 1-H_thr12 = 0.068175732940405814250...`
- `Bmax21 = 0.004995645777776147...`; `Bmax12 = 0.032312056216634542...`; `H_crit_no_beat21 = 1-Bmax21 = 0.9950043542222239...`; `H_crit_no_beat12=.967687943783...`
- `gain(H*=.909081)`: n21 `-0.004539896445236485...`; n12 `-0.001184904054243569...` (both negative).
- w3 c21 proof: outside ≥ .01054039 > Bmax21, so no-beat (strict gain margin) holds for outer n21. Threshold `H_thr` (gain<0) is stricter than actual no-beat `H_crit=1-Bmax`; either is satisfied.

## 5. Worker outputs audit status (poll at cutoff 10:29:43 EST)
- w1: `scripts/01_build_B.py`,`02_hw_search.py`; `outputs/01_build_B.json` (D sizes/ranks/hists/Z match), `02_hw_search.json` (final corrected nonzero search matches .909081; `hill_w`, `ils_w` nonzero). No README/submission yet at poll; no rigorous upper-bound script beyond search at poll.
- w2: `scripts/01_build_D.py`,`02_H_search.py`; `outputs/01_build_D.json` (match), `02_H_search.json` (best_H .909081019973525 all three, direct full-a check matches). No README/submission yet at poll.
- w3: `scripts/01_build_B.py`,`02_mass_table.py`,`03_forced_dfs.py`; `outputs/01_B_stats.json` (match), `03_dfs_{n21,n24,n30}_c21.json` all proved true and sound. No c12 output; no README/submission yet at poll.
- My attempts: `04_audit_c12_dfs.py` (copy of w3 DFS run under my dir) for n21_c12 did not complete within 90 s; no result file. k12/n12 bound not claimed.

## 6. Reproduce
Pinned python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- `scripts/01_base_audit.py` (D/Z/Rphi/threshold base), `02_span_audit.py` (W spans, literal witnesses, weight≤2 masses), `03_exact_Rphi.py` (Decimal80 Rφ), `04_audit_c12_dfs.py` (incomplete c12 attempt), `05_ptc_summary.py` (consolidated audit).
- Outputs: `outputs/01_base_audit.json`, `02_span_audit.json`, `03_exact_Rphi.json`, `05_ptc_summary.json` plus logs.

**Limits:** finite B and exact D spans only; no global/no-Theta proof; effective-rank1 functional gap remains open (search < p*); c12 proof not completed; outer A=n12 excluded only by ideal rate lower bound.
