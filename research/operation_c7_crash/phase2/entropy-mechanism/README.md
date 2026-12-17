# OPERATION C₇ CRASH — Phase 2 · seat `entropy-mechanism` (task-48)

**Seat:** entropy-mechanism · 2026-12-16 · anchor origin/main 01cd173 · wick, CPU only, no commits.
**Corridor:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954. **Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].
**Files (this dir):** `probe1.py|json`, `logconc_graphs.py|json`, `logconc_fS.py`, `logconc_p_random.py`, `logconc_tensor_all4.py`, `subpoisson_probe.py|json`, `p2_fine.py|json`, `p2_support_formula.py`, `p2_phase_analysis.py`, `sym_logconc_n2.py`, `sym_countroots_n2.py`, `second_order_p1.py`, `second_order_n6.py`, `bias_detail.py`, `uncertainty_probe.py`, `summary_probe.py`, `t7_n5_grid.py`, `kkt_bias_search2.py`, `dnn_cert_n2.py`, `conditional_theta.py`, `integrated_bound.py`, `t7_n5_grid.py`, `kkt_bias_search2.py`.

## 0. One screen

1. **[Proved] The entropy–energy inequality has a quantitative, log-free form.** For any minimiser p of m_n(s) put η_n(s):=1−‖p‖₂²/m_n(s) and a_x:=1−p_x/m (x∈supp p). Then
   Δ_n(s) ≥ −(1/n)ln(1−η_n(s)) ≥ η_n(s)/n,   H(p)+ln m_n(s) = Σ_{x∈supp p} p_x[−ln(1−a_x)],   η=Σ_x p_x a_x.
   (H≥H₂ and −ln(1−a)≥a; the equality needs only the KKT identity (W_s^{⊗n}p)_x=m.) This strictly strengthens the tautology H(p)≥−ln⟨p,W_s^{⊗n}p⟩ (which gives only Δ≥0): min over the n≤4 grid, s∈[u1,.60] is **.14164** (n=2,4; s=.60). Conditional interval IT-GAP with c=.14164 ⇒ Λ_n(.60)≥F_{.60}^{-1}(c)=.03039 ⇒ I_n≥.00237 ⇒ **Θ≤3.30981** (observed Δ .181535 ⇒ Θ≤3.30684; integrated variant .013203 ⇒ Θ≤3.30779).
2. **[Proved on the n=2 KKT branch] n=2 log-concavity is exact algebra.** On [u1,.60] the n=2 minimiser has exactly **two support phases**: S21 (|S|=21) on [u1, s*], S20=S21∖{48} on [s*,.60], **s*=.5635461759667169**; p(s)=m(s)W_S^{−1}1, m=1/(1ᵀW_S^{−1}1) rational; dual slacks positive. Exact Sturm counts (SymPy over QQ): the numerators of (log m₂)″ and m₂″ have **0 real roots in (u1,.60)** and are negative ⇒ m₂ and log m₂ are strictly concave on both phases. Δ₂ is strictly decreasing: .224005 → .206235 (s*) → .181535 (.60). *Caveat:* global optimality of the KKT branch is [Numerical] (random starts fail to beat it; Hessian PSD; the DNN SDP certificate fails at s=.60 with gap t*=2.405e−3).
3. **[Refuted] The cheap proof of log-concavity.** Fixed-p log-concavity fails at the minimiser: Var_{q_s}(h)−E_{q_s}[h] = +.01622 (n=2,u1), +.01634 (.60), +.03245 (n=4,u1); and (log m)″=(Var−E)/s²−gᵀH^{−1}g/m. So LC is an envelope-response theorem, not a fixed-law inequality. Also f_S=1/(1ᵀ(I+sA_S)^{−1}1) is not log-concave (423/14060 subset tests), random p fail (35/200), while n=1 log-concavity is **[Proved] for every graph** (m_G=inf_p[c(p)+se(p)] is concave and positive ⇒ log-concave) and all 64/1024 4-/5-vertex graphs pass n=1; 64 4-vertex + 15 random 5-vertex tensor powers pass n=2.
4. **[Numerical] P1 block saturation survives n=6.** p₂⊗p₂⊗p₂ is a KKT point at u1,.56,.58,.60 (residual ≤1e−15; support 9261/8000), 200 PG iterations do not move it, and random zero-sum second-order directions have Rayleigh quotient ≥.93; exact Hessian restricted to the support is PSD at n=3,4 (eigenvalues ≥−4e−17). P1 fails at s=.62 (Phase 1). P1+R30-1 is the all-n amplifier; no other recursion was found (see §3).
5. **[Numerical] Bias of the minimiser.** M_all(p*)=.5550 (n=1,u1) → .5910 (n=2,u1) → .6388 (=2,.60), with **4 equal top modes in orbit (1,3)** (then .3801/.4024 in (2,3)); θ-face max .50054; exact d=2 optima .7115–.7741; n=1 .5550. For *measures* bias(p⊗q)=max(bias p,bias q) (all-character bias; same correction as rigidity/PA3), so block products keep .591 for all n (matches n=3,4). The minimiser is strongly biased, but no inequality converts a minimiser's bias into an entropy bound yet.
6. **No corridor move.** Missing lemmas are now sharper: (i) diagonal deficit η_n(s)≥1−e^{−cn} (EM-1); (ii) envelope-response LC (EM-2); (iii) finite n=2 certificate + P1 (EM-3); (iv) bias-conditioned IT-GAP (EM-4).

## 1. The diagonal-deficit (H₂) entropy–energy inequality — numbers

Derivation: H(p)≥H₂(p)=−ln‖p‖₂²; with η=1−‖p‖₂²/m this is H(p)+ln m_n≥−ln(1−η); apply −ln(1−a)≥a termwise to the exact KKT form. Table (from `probe1.py` / `minimizers_grid.npz`):

| n | s | Δ_n | η_n | −ln(1−η)/n | bias | supp | p_max/m |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | u1 | .32838 | .23411 | .26672 | .5550 | 5 | 1.0000 |
| 1 | .60 | .33053 | .22996 | .26131 | .5715 | 5 | 1.0000 |
| 2 | u1 | .22401 | .30466 | .18168 | .5910 | 21 | .9293 |
| 2 | .60 | .18154 | .24670 | .14164 | .6388 | 20 | .9766 |
| 3 | u1 | .25880 | .46745 | .21002 | .5910 | 105 | .9293 |
| 3 | .60 | .23120 | .41993 | .18153 | .6388 | 100 | .9766 |
| 4 | u1 | .22401 | .51650 | .18168 | .5910 | 441 | .8636 |
| 4 | .60 | .18154 | .43253 | .14164 | .6388 | 400 | .9537 |

The gap Δ−H₂-bound is .040–.069; the bound is .1416–.2667 — positive at every point. The KKT a_x-profile is discrete: at n=2,u1 a∈{.0707×4,.2547×4,.4388×4,.5864×4,.9181×5}; at .60 a∈{.0234×4,.1878×4,.4454×4,.6869×4,.9756×4}; η=Σp_xa_x. Under P1, η_{2k}=1−(1−η₂)^k and the H₂-bound is exactly constant = .14164 on even n (verified: n=4 row), and ≥min(Δ₁,Δ₂) for odd n.

## 2. The n=2 core: exact phase data and log-concavity

- Phase I: support S21 = {0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48}, s∈[u1,.563546176].
- Phase II: S20 = S21∖{48}, s∈[.563546176,.60]. At s*: p₄₈→0, m is continuous (two branches coincide: m(s*)=.0913691), dual gap →0.
- KKT/dual slack at .58: u_min=4.66e−3, dualmin−m=3.27e−3; at .60: u_min=2.28e−3, dualmin−m=6.69e−3. Random-start PG at .58 gives .09715 > formula .09227; at .60 .10046 > .09326.
- SymPy (exact): D(s)=1ᵀW_S^{−1}1 rational; (log m₂)″ numerator deg 38/44 (S21) and 25/28 (S20), num/den positive; Sturm: 0 roots in (u1,.60), sign negative. Same for m₂″ (0 roots in the window). Margins: max slope increase of log m₂ is −6.50e−5 (at .563584); slopes of log m₂ fall .6992→.4997; max slope increase of m₂ is −5.16e−6. So m₂ concavity holds too, but barely at the phase boundary.
- DNN certificate at .60: min t with S≽0, S≤W−mJ+tJ is **t*=2.405e−3** (CLARABEL and SCS agree) ⇒ DNN does not certify global optimality; K1/copositive or a structural argument is needed.
- Other log-concavity tests: all 64 4-vertex and all 1024 5-vertex graphs (n=1), 200 random 6-vertex graphs (n=1), 64 4-vertex and 15 random 5-vertex graphs at n=2 — no violation. f_S and random-p counterexamples above show no pointwise proof route.
- Uncertainty check [negative]: H(p)+H(q̂)=4.985 vs 2log7=3.892 at n=2,u1 (slack 1.09); q̂max=.323; entropy lower bound from q̂max is negative ⇒ Donoho–Stark gives nothing.

## 3. P1, the coupling-constant recursion, and what is actually all-n

- P1 [Conjecture]: for s∈[u1,.60], m_n(s)=m₁(s)^{n mod 2} m₂(s)^{⌊n/2⌋} (equiv. minimiser block product). Evidence: n=3 p₁⊗p₂ exactly, n=4 p₂⊗p₂ exactly (Phase 1), n=5 product KKT (Phase 1), **n=6 product KKT at u1,.56,.58,.60** (residual ≤1e−15) + no negative second-order direction; support counts 105=5·21,100=5·20; 441=21²,400=20²; 9261=21³,8000=20³. Falsifier: s=.62 (Phase 1: n=3 breaks).
- Coupling-constant recursion: R30-1 gives I_n=ln θ−(1/n)ln α_n=∫_{u1}^{1}Λ_n ds/s. Under P1, Λ_{2k}=Λ₂ and Λ_{2k+1}=((2k)Λ₂+Λ₁)/(2k+1) on [u1,.60], so the window integral is block-additive and equals ∫_{u1}^{.6}Λ₂ ds/s=.011143 for every even n (data: n=2=.011143, n=3=.012604, n=1=.018129; total I₂=.047969, I₁=.100650). This is not an independent recursion; **P1 itself is the only all-n mechanism found**: it reduces IT-GAP and LC to n=1,2. No other recursion holds: Δ₄=.224<Δ₃=.259 refutes Δ_{n+m}≥min(Δ_n,Δ_m); under P1 Δ₃=(2Δ₂+Δ₁)/3=.2588 exactly (block average), and Δ₃<(Δ₁+Δ₂)/2.
- If P1 with Δ₂≥.1815 on [u1,.60] holds: interval IT-GAP ⇒ I_n≥F_{.60}^{−1}(.1815)·ln(.60/u1)=.00327 ⇒ **Θ≤3.30684**; also (P3) needs only LC on [u1,.60].

## 4. Mechanism cards

### EM-1 — Diagonal-deficit entropy–energy engine [Proved inequality; Conjecture η-bound]
- **Exact claim.** ∀n, s∈[u1,1], every minimiser p of pᵀW_s^{⊗n}p: Δ(p):=(H(p)+ln m_n(s))/n≥−(1/n)ln(1−η(p))≥η(p)/n with η=1−‖p‖₂²/m_n(s)=Σp_xa_x. If ∃s0∈(u1,.60),c>0: η_n(s0)≥1−e^{−cn} ∀n, then Δ_n(s0)≥c and (P1)/(P2)/(P3) ⇒ Θ<θ (c=.14164 ⇒ Θ≤3.30981).
- **Old no-go broken.** The only entropy–energy inequality on record was H(p)≥−ln⟨p,W_s^{⊗n}p⟩ = a one-line tautology (Δ≥0). Here the slack is bounded below by a quadratic-form statistic η (no logs), with exact equality form via KKT.
- **Why a mechanism.** It converts IT-GAP into a KKT/algebra question about the diagonal share; η is block-additive under P1 (η_{2k}=1−(1−η₂)^k ⇒ same c for all even n; odd n is a block average). It is the positive-deficit object the equality-case programme asks for.
- **Nearest prior.** Rényi H≥H₂; Stage-30 Thm S30-3A.Bridge (Δ_H, F_s); the Stage-30 edge-fraction column 1−‖p‖²/m; Phase-1 IT-GAP.
- **Path to Θ.** η bound at one s0 → Δ≥c → interval IT-GAP (P1) or P3 with LC → Θ<θ.
- **First test.** Done: table above (bound ≥.14164). Next: (a) minimise η over KKT points (is there a KKT point with η≤1−e^{−cn}?); (b) is Σa_x p_x bounded via the a_x-profile 5-level structure? (c) check η on n=7; (d) try an SOS over the ℓ=1 KKT locus for η≥c.
- **Kill.** A sequence n→∞, s∈[u1,.60] with Δ_n(s)→0 (then η→0 for the worst minimiser), or a KKT point with η≤1−e^{−cn}.

### EM-2 — Envelope-response log-concavity (LC) [Conjecture; exact n=2]
- **Exact claim.** ∀n: s↦log m_n(s) concave on [u1,.60] (equiv. sΛ_n′(s)≤Λ_n(s) a.e.); sufficient: m_n concave. Together with SP (∃s0,c: Δ_n(s0)≥c ∀n) ⇒ Θ<θ by (P3). Only [u1,s0] is needed, not [u1,1].
- **Old no-go broken.** A single-point Δ bound is not CC-1 (early freezing is not excluded); LC is the missing amplifier. S30-1C-1's no-naive-convexity killed fixed-p arguments only: the response of the minimiser is essential.
- **Why a mechanism.** Exact envelope decomposition: (log m_n)″ = [Var_{q_s}(h)−E_{q_s}[h]]/s² − gᵀH^{−1}g/m_n (H = tangent Hessian, g = mixed derivative). The first term is positive at the n=2 minimiser (+.0527 at u1), so LC ⇔ "response beats dispersion". H^{−1} is the susceptibility QP of S30-1C-2 (χ₂=1.8626); this gives χ an all-n role.
- **Nearest prior.** Phase-1 (P3); S30-1C-1/2; log-concavity of independence polynomials (different object).
- **Path.** LC+SP ⇒ Θ≤θ exp(−F_{s0}^{−1}(c)(1−u1/s0)).
- **First test.** Done: exact symbolic n=2 LC on both phases; 64+1024 graphs n=1; 64+15 tensor powers n=2; fixed-p/f_S/random counterexamples. Next: test LC at n=5,6 under P1; evaluate both terms of the identity on the n=2 grid; seek a Cauchy–Schwarz proof of the response inequality.
- **Kill.** Any n, s∈[u1,.60] with (log m_n)″>0.

### EM-3 — Finite n=2 rational certificate + P1 block saturation [Numerical/Conjecture + exact algebra]
- **Exact claim.** (a) [Num] the n=2 minimiser on [u1,.60] is exactly the two-phase KKT branch above (s*=.5635461759667169), with dual slacks >0; (b) [Proved on branch] m₂, log m₂ strictly concave; Δ₂ strictly decreasing, .224005→.181535; (c) [Conjecture] P1: m_n=m₁^{n mod 2}m₂^{⌊n/2⌋} on [u1,.60].
- **Old no-go broken.** "finite n=2 gives no all-n statement": P1 turns the whole liquid window into a finite object; "CC-1 is an interval condition": rational phases make an exact interval certificate possible.
- **Why a mechanism.** It is the only path by which the entropy lane reaches all n without a new inequality: base = n=1,2; finite certificate = rational KKT + Sturm + interval log bound; amplifier = P1; margin = Δ₂≥.18.
- **Nearest prior.** P1 (Phase 0); Phase-1 n=4,5; Stage-30 n=2 phase diagram; n=6 KKT (new).
- **Path to Θ.** P1 + Δ₂≥.18 on [u1,.60] + n=1 ⇒ interval IT-GAP ⇒ Θ≤3.30684.
- **First test.** (i) K1/copositive global-optimality certificate at s=.58,.60 (DNN failed, t*=2.405e−3); (ii) interval arithmetic for Δ₂≥.18 on the two rational phases (H is transcendental in p(s): use rational enclosures of logs); (iii) P1 at n=7; (iv) confirm global min with a branch-and-bound over supports.
- **Kill.** P1 fails at n≤8; Δ₂ dips below .18 (none seen: min .181535); no global-optimality certificate obtainable.

### EM-4 — Bias-conditioned IT-GAP [Idea; Numerical support]
- **Exact claim.** [Num] IT-GAP minimisers are strongly biased: M_all(p*)=.5550 (n=1,u1), .5910 (n=2,u1), .6388 (n=2,.60); M_all is constant on block products (max law); top 4 modes are the orbit (1,3), next (2,3). θ-face max .50054; exact optima .7115–.7741; d=3 face reaches .7435–.7534, so a *bias separator* is n=2-only (rigidity R-2/PA3).
- **Mechanism candidate.** Prove Δ_n(s)≥c only on the KKT locus with M_all(p)≥δ (or: Δ_n(s)<c ⇒ M_all(p*)≥δ). This is proof-architect3's fusion F1. It is non-convex/nonlinear and finite at n=2 (49 vars); any valid version must be restricted to KKT points (independent-set laws have bias 1 and Δ=0).
- **Old no-go broken.** Phase-1 "bias is multiplicative ⇒ unbiased powers" is [Refuted] (measure bias: max-law; codes: all-character bias max too). Bias separator dies n-uniformly at d=3. Only a conditional entropy–bias relation survives.
- **Nearest prior.** bias-sdp; rigidity R-2 (block-Marton cap β_k); proof-architect3 C1/F1.
- **Path.** A bias-conditioned IT-GAP on [u1,.60] ⇒ interval IT-GAP ⇒ Θ<θ.
- **First test.** At n=2, minimise H(p) over KKT points with M_all≥.59: is p* the minimiser? Then an SOS for that constrained locus; check whether any KKT point at s∈[u1,.60] has M_all<.5 and Δ<.14.
- **Kill.** A KKT point with M_all<.5 and Δ<.14; or proof that bias cannot imply entropy.

## 5. Synthesis matrix (method × closure; * = untried composition)

| method | closure it could give | status after Phase 1 | untried composition with this seat |
|---|---|---|---|
| bias | rate→θ BDC + BU cap | separator d=2 only; d=3 dead; max-multiplicative | *bias-conditioned IT-GAP (EM-4); minimiser bias .59 (above face .50) |
| θ-SDP/SOS | finite-d bound | θ-tight; BC d2 10.535–10.685 | *use to certify n=2 global optimum |
| DNN/copositive | finite certificate | DNN fails at n=2,s=.60 (t*=2.405e−3) | *K1/copositive certificate for the rational branch |
| entropy-gap | IT-GAP | repaired; H₂ bound .14164 | *this seat: EM-1,2,3 |
| coupling constant | R30-1 | exact identity; P1 n≤5 | *P1 at n=6 (done) → all-n amplifier; no other recursion |
| IDel/count-vector | L_ID | D_pc(7,2)=10; D_int(7,3)∈{35,36} | no link found (minimiser is a 20-support measure, not a 0/1 code) |
| θ-rank | τ≤T i.o.⇒Θ=L_T | τ=(2,≥3,≥3,≥3) | *θ-rank of minimiser supports: not explored |
| homology/Hodge | invariant | no bound | no |
| representation | D₇≀S_n symmetry | type-LP closed | *type-symmetry reduction of n=2 rational phase (used implicitly) |
| number theory | Galois/height | weak | no |
| physics analog | order parameter | Λ=E_q[h]/n | *Λ jump at first-order transition is compatible with LC (LC≠"no transition") |

## 6. Fusion / hostile attack (read: rigidity-mechanism task-50, proof-architect3 task-52; plus lead msg)

**Agreements / cross-checks.** (i) Same M_all-vs-M_prim correction; my measure bias obeys M_all(p⊗q)=max, matching their finding. (ii) My bias numbers .5910/.6388 agree with proof-architect3's pa3_minbias (.591009/.638763) and with its θ-face .50054. (iii) PA3 C2 "fixed-p LC fails at minimiser" agrees with my Var−E=+.01622; they asked for (i) LC₂, (ii) Δ₂≥.18 by interval arithmetic, (iii) P1 at n=6–7: my §2/§3 supply LC₂ exactly on both rational phases, the phase boundary s*=.563546176, and the n=6 P1 KKT test; the interval certificate for Δ₂ is the remaining step (not yet interval arithmetic — Sturm/symbolic only for LC and m). (iv) PA3's C2 is the closest-to-proof lane; I agree.
**Attacks on PA3.** (a) "LC = no first-order transition along s" is wrong as phrased: LC allows *downward* jumps of Λ (they make (log m)″ negative); n=1 has an exact jump at s1*=.618 (Λ .2275→.1459) and is log-concave. The condition is sΛ′≤Λ (Λ cannot decay too fast in s). (b) LC is only needed on [u1,.60], not [u1,1]: the whole-[u1,1] margin is tiny (−1.7e−3 at .9) while the window margin is large (−6.5e−5 relative units near the phase boundary; slope 0.70→0.50). (c) PA3's fixed-p quadratic-coefficient test and my Var−E test are consistent, but Var−E is the exact second-derivative criterion for any degree; quote Var_{q_s}(h)−E_{q_s}[h]. (d) Fusion F1 must restrict to KKT points (independence-set laws: bias 1, Δ=0); without that, bias-conditioned IT-GAP is false.
**Attacks on rigidity-mechanism.** (a) I agree with PA3's hostile audit of R-1: D/δ 1.24→.13 is confounded by δ (d6/d7 δ=.168, d3–5 .087–.109, D/δ non-monotone .77,.63,.67); only the 980-optima d=2 census is clean. (b) R-2's localisation (large global bias ⇒ large k-block marginal bias) is unproved and likely false for full-support top characters (our minimiser top modes (1,3),(2,3) are full support; d3 33-code (1,1,3)). (c) R-2's β_k↗1 risk: β^aff₃=1 already. (d) Their E8 information identity and my Δ share "entropy defect"; an all-n form is missing in both.
**Open fusion proposal.** Use the exact n=2 rational branch as the "finite certificate C" in the amplification normal form (ANF) of PA3, P1 as the amplifier A, and η (or Δ) as the margin ε; the missing certificate is global optimality (DNN fails; try K1/copositive) plus interval Δ₂. The H₂-deficit is the log-free finite target. I also hand to bias-mechanism: minimiser bias .591→.639 with 4-fold (1,3) peak and max-law ⇒ no bias-power escape.

### Post-write peer reads: red-team3, bias-mechanism, arithmetic-mechanism (22:2x)

- **red-team3 audit (accepted).** Its three reductions of my claims are right and I adopt them: (i) the η/n form is a one-line Jensen consequence (Δ=Σp ln(m/p)≥Σp(1−p/m)=η); the H₂ form −ln(1−η)/n is a slightly sharper Rényi corollary; both say the mechanism content is the η lower bound, which P1 supplies — EM-1 is not an independent amplifier without a proof of η (or P1). (ii) exact n=2 LC is conditional on the KKT branch being global (DNN fails at .60, t*=2.405e−3). (iii) P1 at n=6 is KKT/local. F3/F4 accepted: grid numerics are local branches, conditionals are listed as hypotheses.
- **Their question (a KKT point with M_all<.5 and Δ<.1416?) — searched [Numerical].** At s=.6,.58,.56,u1: random-Dirichlet PG does not converge to KKT (median residual .03); a support-solve on the PG support (solve W_S p=m1, check p>0 and dual) gave 4 valid KKT points: at .6 D=.09814, bias .6439, m=.19903, supp 46; at .56 D=.09167, bias .6483, m=.24871, supp 43 (plus near-singular m≈0 artifacts). **None** has bias<.5; all low-Δ (<.1416) KKT points found are strongly biased (.64–.79). Tiny sample — not a proof, but consistent with EM-4.
- **T7 (red-team3 named kill test) — run, no kill [Numerical].** n=5, 6-point grid s=u1,.56,.57,.58,.59,.60: the block product p₁⊗p₂⊗p₂ is KKT (≤2.2e−15); PG and 4 random 5%-perturbed starts at every s return to the product value (best difference 0, i.e. 1e−17); log m₅ slope increases max −.0724 (strongly log-concave). T7 therefore does not kill the P3/interval path (still local, 6 points).
- **bias-mechanism / arithmetic-mechanism.** arithmetic-mechanism reports no overlap with entropy (pathwise count-vector entropy is only a tautology) — consistent with my 'no link found'. bias-mechanism lists bias×IT-GAP as fusion F1; my 4-fold (1,3) peak and M_all(p⊗q)=max facts sharpen the premise but not its H2/BU-BD lane. I accept red-team3 E2/E4 (bias-price curve is smooth, θ-face max is tolerance-dependent, d=3 optima span .546–.766): read 'bias separator' as d=2-only (the exhaustive 980 census), not an equality-case cliff.

## 7. If I could make one bet

I bet the entropy-gap lane is the only one whose implication is already a theorem and whose missing lemma is a single analytic statement about a 7-state thermal system, and I bet the eventual closure is finite: **prove the n=2 rational-branch certificate (global optimality + Δ₂≥.18) and P1**. Concretely I would spend the next hour on (i) a K1/copositive global-optimality certificate at s=.58/.60 (the DNN gap is only 2.4e−3), and (ii) an interval-arithmetic proof of Δ₂≥.18 on the two rational phases, then (iii) a K1/SOS check of P1 at n=6. Confidence this specific course reaches Θ: ~15–20%; the H₂/η route is a new independent target worth a parallel try. Honest: no proof of IT-GAP, LC, or P1 is claimed here.

## 8. Honest dead ends and corrections

- [Refuted] fixed-p log-concavity (Var−E>0 at minimiser n=2,4); support-face f_S logconc (423/14060); random-p logconc (35/200); global logconc on [u1,1] margins are tiny (max slope increase −1.7e−3 at .9) — only use [u1,.60].
- [Refuted] the "min-tensorisation" Δ_{n+m}≥min(Δ_n,Δ_m): Δ₄=.224<Δ₃=.259. Also no superadditivity: Δ₃<weighted avg, equal only under P1.
- [Refuted] Donoho–Stark uncertainty as a handle: H(p)+H(q̂)=4.985 vs 3.892 (slack 1.09), q̂max entropy bound negative.
- [Refuted] pointwise-saturation bound from {1/m}: gives ≤.011 (weak); the "edge-fraction" bound η/n (=Δ−.04–.10) is superseded by the H₂ bound.
- [Correction] "bias is multiplicative for measures" false: M_all(p⊗q)=max(M_all(p),M_all(q)); true multiplicative object is M_prim / code primitive bias. Our measured minimiser bias is therefore constant .591 at all n≥2 (data n=3,4), not decaying.
- [Correction] "LC = no first-order transition" false (see §6(a)); "m is concave ⇒ LC" true but m-concavity is itself only numerical (n=2 exact on branch via Sturm).
- [Numerical caveat] n=2 phase/global optimality is not certified: DNN fails (2.405e−3), random starts are far above (not a proof), Hessian PSD is local. n≥3 minimisers are PG local optimisers (Phase 1 caveat persists). P1 at n=6 is a KKT/local test, not a global minimisation.
- [Dead] uncertainty/heights/representation did not connect; "count-vector" not applicable to a probability measure.

## 9. Repro

All in this dir; `CUDA_VISIBLE_DEVICES= PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B -W error <script>`.
- `probe1.py` → `probe1_results.json`: Δ, η, H₂-bound, bias, support, polynomial coefficients of h.
- `p2_fine.py` → `p2_fine_grid.json`; `p2_support_formula.py`; `p2_phase_analysis.py`: n=2 phase boundary, Δ monotonicity.
- `sym_logconc_n2.py`, `sym_countroots_n2.py`: SymPy exact rational m₂, (log m₂)″, Sturm counts.
- `second_order_p1.py`, `second_order_n6.py`, `p1_n6_check.py`: P1 at n=3,4,6 (KKT/Hessian).
- `logconc_graphs.py`, `logconc_fS.py`, `logconc_p_random.py`, `logconc_tensor_all4.py`, `subpoisson_probe.py`: log-concavity tests.
- `dnn_cert_n2.py`, `conditional_theta.py`, `integrated_bound.py`, `t7_n5_grid.py`, `kkt_bias_search2.py`, `uncertainty_probe.py`, `bias_detail.py`, `summary_probe.py`, `t7_n5_grid.py`, `kkt_bias_search2.py`.

