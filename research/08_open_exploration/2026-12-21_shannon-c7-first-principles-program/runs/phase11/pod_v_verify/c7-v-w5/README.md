# c7-v-w5 (Phase 11) — CE positivity REFUTED, n=2 exact KKT/local certificates vs global gap, alpha carried

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-103` |
| Write scope ONLY | `runs/phase11/pod_v_verify/c7-v-w5/` (phase0–10 read-only) |
| Status | FINAL (16:34 ET); phase11 dirs A/S/V present; no Pod E dir? Pod E workers present; **no Pod T or Pod L phase11 dir at poll**; Pod A root PHASE11_RESULTS16:31, Pod S root16:31; Pod E root PHASE11_RESULTS absent at final poll (worker reports/members present) |

Deliverables: `README.md`, `submission.json`/`submission.md` (6 candidates),
`scripts/{common.py,prior_art_phase11.py,build_submission.py}`,
`outputs/{prior_art_phase11.txt,ce_counterexample_check.txt,n2_kkt_exact_check.txt (initial buggy indexing retained),n2_kkt_resolve.txt,n2_tangent_hessian_check.txt}`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **No complete proof of Θ(C7); corridor unchanged** `3.258840745 ≤ Θ(C7) ≤
  3.317667207`; Θ(C7) open.
- **MAIN Phase-11 result: CE RHS positivity is REFUTED as a universal target.**
  `H−L_n ≥ CE(p):=Σ_x p_x h_bin(p_x/m_n)−nΛ_n ln(1/s)` remains a valid
  inequality, but its RHS is negative at exact global minimizers:
  at u1 the uniform p=1/7^n is in the face P_n (Fourier support {0}), hence a
  global minimizer, and CE→−∞ for n≥2. My independent check
  (`outputs/ce_counterexample_check.txt`): n1 +.382019891; **n2
  −.08683245115**, **n3 −.59025035525**; H×H n6 **−.2130775380**;
  p1⁴ (Pod E w2) −.022906638. Actual H−L is POSITIVE at these points
  (n2 1.4932965, n3 2.2399448, H×H .58806927). Pod E/S/A all converge on
  this; CE alone proves no gap/collision. h1 variant −t ln t fails even
  more (u1 H −.23090754). Any claim CE positive for all known/global
  minimizers is REFUTED; Phase10 only checked tightest H (+.11745586).
  Pod E w4 `M_counterexamples.py` crashed on hbin(0) with t=1 atoms, but
  M_table/w3/w2, Pod S w1/w4/w5 and Pod A w3 independently supply exact
  counterexamples; do not cite the crashed w4 run.
- **True entropy gap remains OPEN/no certified-global counterexample.**
  No proof of any c>0 in `H≥L_n+c n`, H≥17/16L, collision/PZ. All 28 known
  window candidates actual c>0, min `.0980115451` at u1 H n3. CE refutation
  does not refute actual gap. Exponential collision route `q_x≤e^{−cn}` is
  equivalent sufficient target; open. Uniform kernel spectral gap
  `.198062`; simple entropy-decay not quantitative.
- **n=2 global:** exact rational KKT/local minima at s=.56/.58/.60 verified;
  global optimality NOT certified. Candidates:
  m=.0911629981345412 (support21, 14/25), .0922653877108960 (support20,
  29/50), .09325707016762995 (support20, 3/5); m2<m1² exact differences
  7.42612e−5/.000476309/.00094938; u1 tie θ^{−2} product/nonproduct.
  My corrected Fraction solve (`n2_kkt_resolve.txt`): M_SS p=μ1,sum1 exact
  residual **0**, p matches JSON, dual slacks min .0003798391/.0032741909/
  .0066937285>0. My independent tangent Hessian on sum-zero support basis
  (`n2_tangent_hessian_check.txt`): eig min **.1242714823/.1097439414/
  .0962645351**, 2nd .143945/.140529/.097504, max2.52076/2.52532/2.59304
  ⇒ strict positive definite, strict local minima. Pod V w4 audit agrees.
  **BUG flagged:** Pod A w1 JSON `residual_max`≈.18/.16/.18 is bogus: script
  computes Mp with index i=0..m−1 instead of support[i]; my first check
  replicated that indexing bug (`n2_kkt_exact_check.txt` retained), then
  corrected re-solve gives0. Do not cite w1 residual field. w1
  `tangent_eig_min`≈1.8e−16 is projection artifact (extra zero direction);
  W4/my check strict positive values correct. Root Pod A PHASE11_RESULTS
  reports zero/strict correctly.
  **Global lower bounds:** DNN `.0908519722822` (all s; SCS floating);
  K1 copositive `.091080363083`(.56), `.091954596054`(.58),
  `.092765172912`(.60 exact rational). Gaps candidate−K1
  **8.263505e−5 / 3.107916e−4 / 4.918973e−4**; K1 closes ~73% of DNN→candidate
  at .56; K1 .56/.58 and DNN numeric, not interval-certified. K1 strongest
  known lower; **global optimality NOT proved**. No better minimizer found:
  w1 260 PG starts×300 iters .56 best .09118998>candidate; .58/.60 matches;
  w4/w5 support searches no better. .56 candidate nonproduct, breaks
  translation symmetry; translation average .09172244898>candidate by
  .00055945; M=W⊗W has20 negative eigenvalues s>u1 (DNN/PSD not tight);
  coarse B&B weak; no K2/interval cert. No counterexample to candidates
  being global; no proof.
- **α(Q_H²)=21 carried exact finite**; no Pod L phase11 dir/new claim;
  α(G′)=20,no22-set; finite Θ(Q)≥√21=4.582575695, lift1029
  rate3.1773805237, α(Q³)≥84, α(Q⁴)≥441, δ₂=.2283533875; θ(Q)=
  5.216754752740535 and Θ(C7) open; no asymptotic bound. No Pod T phase11;
  carried tensor status unchanged.

## 1. CE positivity refutation (values and scope)

At u1, uniform p=1/7^n has Fourier support{0}⊂B^n, hence p∈P_n and is exact
global minimizer with m=θ^{−n}, t=(θ/7)^n, Λ=2u1/(1+2u1)=.52604754180084,
nΛln(1/u1)=.30976972621937 n. My independent values
(`outputs/ce_counterexample_check.txt`): n1 Σp h_bin=.6917896173, target
.3097697262, CE+.3820198910; n2 Σp h_bin=.5327070013, target .6195394524,
CE−.08683245115; n3 .3390588234−.9293091787=−.59025035525; H×H n6
h_bin(.5553985745)=.6869965560, target .9000740940, CE−.2130775380. Actual
H−L=n ln(7/θ)=.7466482615n>0 at uniform; H×H .58806927. As n grows CE→−∞.
Pod E w2 uniform n1..n8 negative for all n≥2 (n4−1.039214, n5−1.435941,
n6−1.796570,...), p1⁴ exact global at u1 −.022906638; Pod E w3 same values
and h1 variants; Pod E w4 M_table 36 rows min CE−.974 at u1 Kperp n5,
negative also uniform n2/n3,H×H; Pod S w5 coset n3 witness min−.555359714
(actual gap2.15743>0), n3 max-atom vertex −.0111313, random LP vertices
negative; Pod A w3 README exact uniform n2/n3 negative and explicitly says
CE not uniformly positive. All actual H−L positive/H≥CE. So CE positivity
target is REFUTED; CE inequality valid but cannot prove any c>0. h must be
binary; h1=−t ln t fails at H (−.23090754) and 24 rows (w4).

## 2. True gap/collision still open

Pod A root: no proof any c>0/β, no certified counterexample; H≥H2=L_n+ln(1/q_x),
so exponential collision q_x≤e^{−cn} proves gap; Rényi-2 row bound dominated
by H2; max atom only qx≤1. Pod S root: no proof/no counterexample; Gibbs
identities verified; uniform kernel K=(θ/7)^nW^⊗n eigenvalues
1,.801938×2,.356896×2,0×2 spectral gap .198062; no quantitative entropy
decay; off-diagonal conditional mass carries most entropy (uniform n3
H(Y|X)=3.1694 vs diagonal bound .3391); CE insufficient. Pod E w2/w3/w4/w5:
all actual gaps positive, uniform counterexamples only to CE; no collision
counterexample. n2 random LP vertices CE some below weak target; actual
gaps pass; no H−L counterexample. All known window candidates min actual c
.0980115451 u1 H; no proof.

## 3. n=2 exact KKT/local certificates and global gap

Pod A w1 `01_exact_kkt_candidates.json`, my corrected check
`outputs/n2_kkt_resolve.txt`: s=14/25 support21 m=13190812676266797/
144694809804295625=.0911629981345412; 29/50 support20
m=60526034141811/655999347571844=.0922653877108960; 3/5 support20
m=143104/1534511=.09325707016762995. Re-solving M_SS p=μ1,sum1 gives exact
residual0 and p identical JSON; exact dual slacks min .0003798391/
.0032741909/.0066937285>0. m2<m1² exact at .56/.58/.60 (diff
7.4261198e−5/.0004763089/.0009493802); at u1 m2=θ^{−2} product/nonproduct tie.
My tangent Hessian sum-zero basis eig min .1242714823/.1097439414/
.0962645351, 2nd .143945/.140529/.097504, max2.52076/2.52532/2.59304 ⇒
strict local min. Pod V w4 `audit_n2_kkt.out` actual residual0 and same
strict eig; labels w1 residual_max bogus and tangent min artifact. Pod A
root uses corrected values.

DNN lower .0908519722822 (all s; SCS; Pod A w4 table) and K1 lower
.091080363083/.091954596054/.092765173 (.60 exact rational). Candidate−K1
gaps 8.2635e−5/3.1079e−4/4.9190e−4; K1 numeric at .56/.58, DNN all numeric;
no interval cert. K1 strongest; global optimality OPEN. No better candidate:
Pod A w1 multistart .56 best .09118998>candidate; .58/.60 match; Pod A w4/w5
support searches none lower; translation average .09172244898 worse by
.00055945; M20 negative eigenvalues; B&B coarse weak; no K2/interval.
Valid exact rational KKT/local-min certificates, not global proof; no
counterexample.

## 4. CE/Gibbs structure, α carried, prior art/hygiene

At u1 t=p/m, Wt=1, Σt=θ^n, q marginals p; H−L=mH_normal(t);
H(Y|X)=H−L+nΛln(1/u1); CE binary valid; full conditional entropy needed
beyond diagonal atom. H≥H2 and exponential collision route isolated open.
α(Q_H²)=21 carried independent Phase9 validation (my binary MILP
`kInfeasible`204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a
kOptimal a3; fixedW a1–3 all kInfeasible); no Pod L phase11/new claim;
α(G′)=20,no22-set; finite only Θ(Q)≥√21,lift1029 rate3.17738; θ(Q),
Θ(C7) open; no Pod T phase11. Prior: CE/Gibbs/PZ/collision internal Pod
E/S/A phases5–11; information-theoretic decomposition standard; copositive
K1/DNN internal Pod A; no new external prior hit. Hygiene: Pod A w1
residual_max bogus/tangent_eig_min artifact (caught Pod V w4 and my check);
Pod E w4 M_counterexamples crash hbin(0); Pod S w5 log contradictory note
'CE RHS positive' for cosets while min negative/root correct; Pod A/S root
16:31; Pod E root absent at poll; no Pod T/L phase11; no pycache from me.
**No complete proof of Θ(C7); CE target refuted but true gap open; n2 global
uncertified; α=21 carried finite; no asymptotic Θ bound.**

## 5. Late root cross-check + cap-aware phi_s (16:34 ET)

Pod E `PHASE11_RESULTS.md` appeared 16:32 and matches: CE positivity REFUTED at
exact uniform global minimizers n≥2 (n2−.086832451,n3−.590250355,n4−1.039214,
n5−1.435941,n6−1.796570,n7−2.134953,n8−2.460407; c→−.309769726), also H^{⊗m}
vertices m=2 n6 −.2130775,m=3 n9 −.671861,m=4 n12 −1.182279,m=5 n15 −1.711047→
−∞ and nonuniform p1⁴ −.022906638; h1 variant fails more. True gap H−L>0
(uniform n ln(7/θ)=.746648n); no TRMI/entropy/collision/PZ counterexample.

New proved cap-aware row bound: row K_x diagonal r=p/m, offdiag atoms≤s>1/2;
min entropy with atom r and others≤s is φ_s(r)=h_bin(r) if r≥1−s else
−rlnr−slns−(1−r−s)ln(1−r−s); valid φ_s≥h_bin. But ψ=Σpφ_s−nΛln also
negative at uniform n≥4: n1+.382020,n2+.376014,n3+.002639,n4−.394651,
n5−.768574,n6−1.118733,n7−1.452226,n8−1.775378; H⊗H n6−.213078. So cap-aware
bound insufficient. Slack identity M_bin=H−L−Δ with Δ=Σp(1−r)H(w_x)≥0
offdiagonal conditional entropy: uniform n2 H(Y|X)=2.112835 vs Σp h=.532707
Δ=1.580128; n3 H(Y|X)=3.169253 vs .339059 Δ=2.830194; H×H n6 Δ=.801147; H
Δ=.176579; p* .287269; S62 .171199. Proof must use full row conditional
entropy/offdiagonal compatible-neighbor structure; diagonal/cap alone fails.
Quadratic h_bin≥4ln2 t(1−t) verified; M_quad positive sparse H .076345,
p1⊗H .009535 but negative uniform/H×H −.215436; also insufficient. 36-row
table 29 positive/7 nonpositive, min positive c .013957 at p1²⊗p2 n4; these
are not uniform proof. My verdict unchanged: CE/φ_s positivity REFUTED as
universal target; true H−L gap/collision/PZ/TRMI OPEN, no certified-global
counterexample; n2 strict local/exact KKT only, global open; α=21 carried
finite; no complete proof of Θ(C7). Pod E root now present; Pod A/S roots
matched; no Pod T/L phase11; no pycache from me.
