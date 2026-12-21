# c7-v-w5 (Phase 14) — sequential Rphi audit + m4 Q_H² codes/upper bounds

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (4 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/{sequential_phi_check.txt,prior_art_phase14.txt}`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **Sequential scalar collision bound Rφ: OPEN/PARTIAL, no counterexample,
  no proof.** Identity `H(p)−L_n=Σ_i E H(q_i)−nΛ_n ln(1/s)` and `H(q_i)≥φ(C_i)`;
  Rφ positive all tested known points. Pod E w4 21 rows all positive, min
  **Rφ=+.15249066 at H n3 u1** (Eφ.60252771,target.45003705,EH.74407168);
  next H s=.6 +.19729846, H×H n6 +.30498133, p1 +.32795693,p2 +.43168535,
  p1³ +.98387080,p1⊗p2 +.75964228,uniform n1/2/3 +.73993289/+1.47986578/
  +2.21979867; p1⁴ +1.31182773,p2²+.86337070,p1²⊗p2+1.08759922; S62
  +.40748063,S65 **+.43965000**,p*+.48309750,S20+.35922273,S20²+.71844545,
  branchA+.32912720,Kperp n4+.94504581. Pod E w2 76 points any_R_le0 False,
  min overall H n3 u1+.152490663 (Rφ/n .050830221). Pod V w2 independent
  pilot reproduces lead; Pod V w4 audit; Pod V w1 initial audit buggy
  Eφ=∞ (later fixed17:26:59, matches); my independent check
  `outputs/sequential_phi_check.txt`: uniform n1 C.36299394075,φ1.0497026173,
  H1.0564179877,target.3097697262,Rφ.7399328911; p1 n1 m.30141660917,
  E.2341131806,target.1378604976,EH.4662363948,Eφ.4658174298,Rφ.3279569322.
  Product scaling Rφ additive: H×H=2Rφ(H), p1^m=m p1, p1⊗p2 sum, etc.
- **ROOT CORRECTION S65:** Pod E root17:27:58 flags w4 S65 row
  `Rφ=.42944103,m=.028770445614` as **outlier wrong support/weights**;
  w1/w2/w5 exact agree **Rφ=+.43965000, Eφ.70813756,target.26848756,
  m=.02876547253323668**. Use corrected; w4 all-positive/min unchanged.
- **Bounds too weak:** φ≥1−C fails at H: Σ(1−E C_i)=.412153<target.450037 ⇒
  Rφ would be −.037884 negative though true +.152491. Rényi2 φ≥−ln C passes
  every tested row; R2 min at H u1 +.081251 (c2 .0270837); cleaner sufficient
  target Σ E[−ln C_i]≥nΛln+c n still unproved. No uniform c>0 proof; no TRMI
  proof; true entropy gap open.
- **m4 Q_H² rep(1,1,2,3): no code >225 found; exact α(G²) open [225,299].**
  G 343 vertices deg80 edges13720/27440 directed; α(G)=15 exact; θ(G)=
  17.307456172184565; θ(G²)=θ(G)²=299.548039152 ⇒ floor299. Product A×A
  size225 verified zero conflicts (25,200 pairs); lift order49 →11,025=105²
  words in C7^8 rate3.201085873, below carried lower3.258840745; target226→
  11074,248→12152 not reached. Pod S w2 search: best225, found_gain false,
  row-fibre saturated, 225 single-removal refills none, ILS destroy/repair
  k≤8 ~110s no gain, stopped at wrap (heuristic not proof). w3 structural:
  full row15 forces adjacent rows empty; 46 max sets private independent≤1;
  single-row private reduction gain≤0; no >225 construction; sampled only.
  w1 row-fibre clique LP:14,798 maximal cliques distribution7:4851,8:2058,
  9:3430,10:1715,11:1029,12:686,13:686,16:343,max16; m_x∈[0,15],
  Σ_{x∈C}m_x≤15 (valid: columns selected in clique rows form independent
  set in G); LP upper321.5625; MILP120s time limit incumbent310 (counts
  0:52,1:272,2:19), solver dual upper320,gap.03226; best upper320 far above
  225/299; incumbent not realizable code; too weak. w4 θ=θ′=17.30745617218,
  Schrijver no improvement on G²; inertia43705/Hoffman20048 useless;
  current w4 JSON **S_size field typo81 should80** (including0); flagged not
  used; earlier buggy draft θ′6797.59 retracted/removed. G² degree6400.
  No theta-tightness proof; target≥300 impossible since θ²<300; no new C7
  lower beyond3.201 below carried; no corridor move. **ROOT S17:27:28 agrees.**
- **Carried:** α(Q_H²)=21 exact finite Phase9; m4 exact state from Phase13:
  (1,1,2,3)=15,(1,1,1,3)=15,(1,1,1,2)=15,(0,1,2,3)=14,(1,1,2,2)=14
  (w3 kOptimal14 347.4s),(0,1,1,3)=14,(0,0,1,2)=10;(0,1,1,2)14≤α≤15
  (my independent no16_0112 confirmed≤15 earlier). α(C7^4) authority ONLY
  108≤α≤112 (Lean114); never108 upper; corrected upper via112 m≤16.
  θ(Q)=5.216754752740535 open; finite Θ(Q)≥√21 etc; no Pod T phase14;
  no Θ(C7) proof.
- **Hygiene:** Pod V w1 row audit initial broken Eφ=inf, later fixed; Pod S
  w4 initial θ′6797.59/S_size81 bug rejected by w5, corrected but S_size
  still81 typo; Pod S w3 wrote `maxsets_sample.npy` binary phase14 and w2
  likely npy witnesses; binary flags; Pod E root corrections applied;
  Pod E/S root docs present17:27:28/17:27:58; Pod V root not polled; no
  Pod A/T phase14 dir; no pycache from me. **No complete proof; corridor
  unchanged.**
