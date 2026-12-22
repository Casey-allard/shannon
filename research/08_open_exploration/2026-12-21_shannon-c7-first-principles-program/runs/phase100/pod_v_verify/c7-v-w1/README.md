# c7-v-w1 — Phase-100 FINAL: literal H_B false (=1) via support annihilator; restricted H_W certificate closes rank(U|_W)≥2; effective-rank1 gap remains; no actual counterexample/rate raise

Receipts: outputs/own_early_literal_HB_counterexamples_phase100.json, own_phase100_audit.json, deepsearch_phase100_audit.json, phase100_claim_audit.json.

## 1. Literal H_B counterexamples (important correction)
Literal H_B=max_{a∉rowspace(K_B)} P_B(a·y=0) is **not ≤H_thr; it equals 1 for all three B**, because D_B spans W=span(D_B) strictly smaller than V=ker K_B; choose a∉rowspace(K_B) vanishing on all D_B ⇒ P0=1. Verified mod7 witnesses (D a=0 on every row, rank(K+a)>rankK):
- n21: K rank7,Vdim14,Dspan rank13; a=[0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0].
- n24new: K rank8,Vdim16,Dspan rank14; a=[6,1,0,…,0].
- n30new: K rank10,Vdim20,Dspan rank19; a=[0,0,0,0,0,1,0,0,0,0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0].
w4 `span_rank13`/max P0 .90908101997 was over nonzero residual functionals on W; it omitted the annihilator(W) v=0 degenerate functional. Any theorem must restrict to **a nonzero on W=span(D_B)** (or handle annihilator separately). These a are not actual rate counterexamples (they vanish on support).

## 2. Restricted H_W certificate (rigorous, workers w1/w3/w4 agree)
Bmax gain-budget = δ(1−p*)/(δ+c) = .004995645777792601 for outer A=n21; Bmax12=.03231205617408525. Certificates prove **every nonzero functional on W has outside mass >Bmax** (not just observed):
- n21: forced rows weights0,3,4,5,6 span rank11/d13; residual dim2,48 nonzero functionals enumerated, min residual outside .09091898002647508 >Bmax; rank-robust deletion checks valid.
- n24new: forced weights0,3,4,5,6 span rank12/d14; residual dim2,48 functionals min .09091898002647505 >Bmax.
- n30new: forced weights0,3,4,5 span9; weight6 30 rows allows≤3 misses; 146 rank-drop branches, 348,342 functionals, 48 survive weight7 budget, min outside .09091898002647508 >Bmax. w3 independent crosscheck reproduces count348342 and min; w4 independent branch certificate agrees. Rigorous flags true.
Thus **H_W≤1−Bmax=.9950043542222073**, not the brief's H_thr=.98946 (upper .995>Hthr; so requested H_thr bound is NOT proved). Observed residual max zero .90908101997; exact global H_W not proven (w4 "exact max" wording overstates; w1/final only claims >Bmax).
For rank(U|_W)≥2: choose β(t_A)=0 with βU|_W≠0; a=U^Tβ nonzero on W; mass outside hyperplane>Bmax; those rows map outside span(t_A), bad mass B>Bmax; gain≤δ(1−B)−cB≤δ−(δ+c)B<δp* → cannot beat current effective p*, outer A=n21. Outer A=n12 trivial: R_A0/12=.04659069 and Rmin/12=.04629470 both>γ21; also Bmax12<.0909 so certificate excludes rank≥2 too (w1 caveat over-conservative).

## 3. Remaining logical gap: ambient rank≥2 with rank(U|_W)≤1
Only U|_W affects distribution. If rank(U|_W)≤1, hyperplane certificate does NOT apply even if ambient rank(U)≥2 or rank(U|_V)≥2; w2/w3 theorem says "rank U≥2 choose β on im(U)" and can fail when im(U) has extra vector outside U(W) while U(W)⊆span(t*). In that case effective scalar functional ℓ on W; gain can occur only if ℓ maps enough mass to ±1; ±2/±3 incur large losses. w2 finite SA/search P1max n21 .49685349,n24new .49845663,n30new .51019044 all<p*=.52604754, but **n30 P1max 369 stochastic evals—not exhaustive proof**; dense rank1 searches finite. No actual counterexample or candidate K/RREF/rank/D/hit/Decimal found; no new record/propagation. PodE at snapshot scripts only no candidate.

Constraints: recurrence-only NOT−lnα/capacity/Θ; finite only, no global/all-n proof; corridor unchanged3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954; Rφ sole live positive unproved; R2 dead finite; α(C7⁴)=108 never upper authority108–112 Lean114; n2 OPEN.
