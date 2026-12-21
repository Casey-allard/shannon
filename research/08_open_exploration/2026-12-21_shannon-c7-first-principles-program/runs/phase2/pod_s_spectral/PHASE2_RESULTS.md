# Pod S — PHASE 2 RESULTS (task-61, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:** only
`runs/phase2/pod_s_spectral/`. **Status:** Phase-2 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no unproved
all-`n` claim promoted to a Θ bound. Phase-0/1 inputs read-only.

**Phase-2 focus:** seek a genuinely different monotone multiplicative
invariant/closure beyond `F_2`/`ρ_2` (which is supermultiplicative and
numerically θ-tight), using graph-limit/asymptotic-spectrum/weighted-type
ideas with a new hypothesis; falsify candidates exactly.

---

## 1. Bottom line

**No new admissible monotone multiplicative invariant/closure with a strict
value below θ(C7) was found; the main new graph-limit hypothesis was falsified
exactly on a finite-F class and its finite-testbed sub-θ extremals were
falsified on disconnected graphs and monotonicity.** All Phase-2 candidates
are either (i) exactly θ-tight/≥θ, (ii) invalid on explicit small graphs, or
(iii) conditional with an open all-`n` axiom.

## 2. Main lead hypothesis: reflexive hom-density monomial algebra

### 2.1 Exact multiplicative data
Let `G^refl` be the reflexive closure with adjacency `I+A_G`. Then
`I+A_{G⊠H}=(I+A_G)⊗(I+A_H)`, i.e. `(G⊠H)^refl = G^refl×H^refl` (categorical
product). For every loopless finite graph `F`,

```
t(F,G^refl) := hom(F,G^refl) / |V(G)|^{|V(F)|}
```

is **exactly strong-product multiplicative**: `t(F,(G⊠H)^refl)=t(F,G^refl)t(F,H^refl)`
(proved; verified by exact rational counts, w5: `t(K2,C5^refl)=3/5`,
`t(K2,(C5²)^refl)=9/25`, etc.). Hence any real-exponent monomial
`f(G)=∏_F t(F,G^refl)^{e_F}` is exactly multiplicative, with `t(F,K_n)=1`, and
on edgeless `K̄_m`, `t(F,K̄_m)=m^{-d_F}` with `d_F=|V(F)|-c(F)` for connected F
(disconnected F factor into components).

*Correction:* complement hom densities are **not** multiplicative (they are
OR/disjunctive, not tensor): with standard hom-density normalization
`t(K2,H)=2|E(H)|/|V(H)|²`, `t(K2,C5bar)=2/5`, `t(K2,(C5²)bar)=16/25 ≠ 4/25`;
the lead notes' earlier `0.2/0.32` values were `|E|/n²` (w5 audit).

### 2.2 Exact falsifications
- **Positive-exponent monomials fail validity:** if all `e_F≥0` and some
  edge-containing `F` has `e_F>0`, `f(K̄_m)→0<m=α(K̄_m)`; if all those exponents
  are 0, `f≡1` (not `≥α`). Proof elementary (w2/lead).
- **Simple negative exponents fail validity/monotonicity:** `f=1/t(K2,G^refl)`
  gives `5/3<2=α(C5)`, `7/3<3=α(C7)`; and `t(K2,C5)=3/5>3/7=t(K2,C7)` although
  `C5≤_c C7` — a single reflexive density is not cohom-monotone. (`f=1/t(K2)`
  also has explicit monotonicity counterexample `K2⊔K1 ≤_c P3`,
  `9/5>9/7`, w5.)
- **LP over monomials, F set of all connected loopless graphs with ≤5 vertices
  (38 F) and a 161-graph testbed** (C5,C7,C5²,C7²,C5×C7,Petersen,correct G27,
  cycles/paths/bipartite/random n=6..10; validity `f(G)≥α(G)`, edgeless
  growth `−Σe_F d_F≥1`): optimum is **`f(C7)=3.5`** (not below θ=3.317667).
  Lead's 9-F LP gave the same 3.5; adding K4, diamond, paw and all 5-vertex
  motifs keeps 3.5.
- **Exact identity explaining 3.5 (w2):** for all 31 connected loopless `F≤5`
  vertices, `hom(F,C7^refl)=(7/6)·hom(F,C6^refl)`, equivalently
  `t_F(C7)=t_F(C6)(6/7)^{d_F}` (all exact integer checks). Hence any such
  monomial with `f(C6)≥α(C6)=3` and edgeless exponent `≥1` satisfies
  `f(C7)=f(C6)(6/7)^{Σe_F d_F}≥(7/6)·3=7/2`. LP dual marginals are nonzero only
  at C6 and edgeless (w2/w5: dual objective/primal log agree to 2e-15,
  stationarity/complementarity ~1e-15; exponents nonunique/ill-conditioned,
  so 3.5 is a numerical LP optimum, not an exact rational proof).
  The identity fails first at `F=C6`: `hom(C6,C6^refl)=858`,
  `hom(C6,C7^refl)=987`, `(7/6)·858=1001`.
- **Extending F beyond 5 vertices:** adding `C6,C7,C8,C9,P6,P7,P8` drops the
  finite-testbed LP to `√10=3.16227766` (forced by exact `α(C7²)=10`) and with
  the known all-n lower-bound constraint `f(C7)≥Θ_lo` reaches
  `Θ_lo=3.2588407547461085`. These sub-θ extremal monomials are **falsified as
  global upper bounds**:
  - **Disconnected graphs (w5, exact rational t + exact α):**
    extended LP: `K2⊔K1⊔K1` (α=3) `f≈0.187`; `P3⊔K1` (α=3) `f≈1.470`;
    `extended_with_Theta_lo`: `0.195`, `1.455`; lead 9-F LP: `K3⊔K1` (α=2)
    `f≈0.590`, `P3⊔K1` `f≈2.847`. Huge margins vs float noise.
  - **Connected-pair monotonicity failures (w2):** lead LP: `conn5_2→conn5_8`
    with `f=3.1799>2.5992`; extended LP `4.1118>4.0000`; etc.
- **Ordinary (loopless) hom-density monomials:** no finite monomial is a
  normalized cohom-monotone α upper bound: for edge-containing F,
  `t_F(K̄_m)=0` and `t_F(K_n)=0` (zero/normalization conflict); proved w2.
- **Conclusion:** multiplicative graph-limit data from reflexive hom densities
  do not produce an admissible strict bound in the tested classes; natural
  monomials either ≥θ/≥3.5 or fail validity/monotonicity on explicit small
  graphs.

## 3. Closure-operation hypotheses (w2; exact)

- **Catalytic closure:** for multiplicative F, inf/sup catalyst transforms
  equal F; for submultiplicative F the sup transform equals F; for
  supermultiplicative F the inf transform equals F. Hence θ, χ̄_f, H_f are
  unchanged; α/ρ2 give trivial inf-catalysis (sup at C5 ≥5/2>θ(C5)); power
  `F^p` fails normalization/validity (`θ^{1/2}(C5)=5^{1/4}=1.495<2`). No new
  valid monotone submultiplicative parameter.
- **Target/cover closure** `f_β(G)=inf{β(T):G≤_c T}`: always cohom-monotone;
  if β cohom-monotone then `f_β=β` (θ,H_f,χ̄_f,α,ρ2 fixed). If β is
  submultiplicative, ≥α, `inf β=1`, then `f_β` is a valid monotone
  submultiplicative normalized upper bound on Θ (new scalar closure; not
  additive). **Exact counterexample for β=Φ_box=1+r_+:** recorded
  `Φ_box(C7)=3`, `Φ_box≥α` ⇒ `f_β(C7)=3`; if `f_β` were submultiplicative,
  `f_β(C7²)≤9`, contradicting `f_β(C7²)≥α(C7²)=10`. So target closure of
  Φ_box is not submultiplicative (tempting 3<θ invalid).
- **Operator norm** `F(G)=‖I+A_G‖_op`: exactly multiplicative (Kronecker), but
  `F(K̄_m)=1<m=α`; `|V|/(1+ρ(A_G))` fails C5 (`5/3<2`). No candidate.
- **Larger-F/extended monomial LP** results as in §2.2: finite-testbed sub-θ
  points invalid on disconnected graphs and monotonicity.

## 4. Weighted-type / type-adaptive results (w1)

- **Formal Vrana analysis:** any `f∈Δ` has refinement `F_f(G,P)` satisfying
  P1–P4 and `f(G)=max_P e^{F_f(G,P)}`; conversely any P1–P4 `F` gives
  `f_F(G)=max_P e^{F(G,P)}∈Δ`. A strict weighted-C5 gap
  `C(C5,p*)<λ(C5,p*)` produces, via the G-join formula and Zuiddam on the
  finite blow-up `C5[q]`, a spectral point with `f(C5[q])<θ(C5[q])` — a new
  point for the **weighted blow-up category** — but **no conclusion
  `f(C7)<θ(C7)` follows**. `C(G,P)=min_f F_f(G,P)` is a pointwise infimum,
  not a P1–P4 refinement; minimizers cross: `θ(C5)=√5<5/2=H_f(C5)` while
  `H_f(G27)≤7<9=θ(G27)` and `H_f(C7)=7/2>θ(C7)`. By W32.3 any `f≤θ`
  pointwise has `f(C7)=θ(C7)`, so θ-strengthenings cannot be strict C7
  engines.
- **Exact types n≤4 (all 120 C5 types):** `α(H_n(P))=θ(H_n(P))=θ'(H_n(P))` to
  ≤2e-10; θ is α-tight; finite `θ`-vs-`e^{nλ}` deficits are convergence to
  Marton (Vrana Prop 3.4), not asymptotic gaps. Named types:
  `P=(1^5)/5`: `α=25` exact (HiGHS), `θ=30.0000000` (SCS orbital),
  `λ=log√5`, `e^{5λ}=55.9017`, **Schrijver `θ'=29.0018117<θ`** (first strict
  type-class separation, still >α). `P=(2,1,1,1,1)/6`: α=45 exact,
  θ≈45.000308, e^{6λ}=108. n=7 types numerical only.
- **New candidate `F_{θ'}`** (Schrijver θ′ refinement): α≤θ′≤θ;
  `C(C5,P)≤F_{θ'}(C5,P)≤λ(C5,P)`, exact uniform pin `F_{θ'}(C5,U)=log√5`;
  graph-level cohomomorphism monotonicity of θ′ proved by pushforward
  `Y=PXP^T` (fibers cliques; trace/objective/edge-zeros preserved). **Not
  proved/failed:** P1–P4 for `F_{θ'}` open (θ′ not shown spectral), G27
  positive control fails (`θ'(G27)=9>7`), no asymptotic gap below λ at any
  type. Missing lemma: uniform-in-n `θ'(H_n(P_n))≤exp(n(λ(P)−ε))` at some P
  plus P2/additivity.
- No spectral point with `f(C7)<θ(C7)` produced; weighted-C5 reduction
  remains broken.

## 5. Non-θ-dominated nonconic invariants (w3)

- **Exact subgraph hierarchy (ESH, Gaar ESC constraints) on the theta SDP:**
  C5, C7: ESH_k = α exactly for k=3,4,5 (C5 `2`; C7 `3`). **C7²: ESH_3 =
  11.006915728, ESH_4 = 11.006915716 = θ(C7)²=11.006915699** (within solver
  tolerance ~3e-8; no improvement over theta at n=2; α=10, ρ2≈10.01). ESH_5
  not completed (5061 orbits; timebox). Thus ESH is exact on C5/C7 already at
  k=3 but collapses to θ² on C7² for k=3,4: fixed-level ESH closure appears
  θ-tight; no exponential deficit.
- **Cvetković inertia bound** `B_n=n_0+min(n_+,n_-)` for `A_{C7^n}` computed
  exactly via `A_{C7^n}+I=(A_{C7}+I)^{⊗n}` and cubic-field arithmetic:
  `B_1=3, B_2=21, B_3=117, B_4=825, B_5=5853, B_6=45765, B_12=5514885897,
  B_30=1.0148569e25`; `B_n^{1/n}=3,4.5826,4.8910,5.3594,5.6686,5.9807,…,6.8163`
  → rate 7>θ. `B_2=21>θ²`; exact zeros at n=6,12,30. Shifted scalar bound
  `min_{c≠0} n_+(I+cA_n)=B_n`; variable-matrix π_+ nonmultiplicative
  (`π_+(C5²)≥5>4=π_+(C5)²`). **Killed.**
- **Other:** Schrijver θ′≈θ on C5,C7,C7bar,C7²; fractional clique cover C7^n =
  `(7/2)^n` >θ; PSD box `Φ_box(C7⁴)≤147` root 3.482>θ; Schatten-p G_p≥3.512;
  no surviving locally defined bound with exponential absolute deficit.

## 6. Asymmetric / tensor-root corners (w4)

- **K̄2 forcing theorem (exact):** every convex-corner functor satisfying C1
  and C3 has `C(K̄_m)=simplex{x≥0:Σx≤1}` ⇒ `f(K̄_m)=m`. Kills wrong-side
  corners: `VP(G)` (C7 7/3<α), `TH(G)` (C7 θ(C7bar)=2.1099<3), antiblocker
  `C_θ(G)^*` (same). All have C(K̄2)=cube/square, f=1<2, C3 fails.
- **Asymmetric enlargement `C_λ(G)=conv(TH(Ḡ)∪λ VP(G))` killed exactly:**
  for vertex-transitive G, `f_λ(G)=1/max(1/θ(G), λα(G)/n)`. C5=√5 tight for
  λ≤1; C7=`7/(3λ)` for λ>7/(3θ)=0.7033054214; C7<θ requires λ>0.7033054214,
  whereas K̄2 C3/validity requires λ≤1/2 (exact gap 0.2033054). C7² at λ=1/2
  gives 9.8<α=10; product W32.3 `f(C7)f(C7bar)≥7` fails for λ that lower C7.
  Deceptive λ=3/4: C5=√5, C7=3.111<θ, G27=6, but K̄2=4/3<2 and product
  6.564<7.
- **Tensor-root corners** `D_k^A(G)={x:x^{⊗k}∈C_θ(G^k)}`,
  `D_k^B(G)={x:x^{⊗k}∈TH(Ḡ^{⊠k})}`: down-closed, C1; A C2-left proved/C4 open;
  B C4 proved/C2-left open; convexity/C2-right/C3 open. For vertex-transitive
  G value is exactly θ for every k (`C5=√5,C7=θ,C7²=θ²,G27=9`); strict set
  enlargement `D_2^A(C5)⊋TH(C5)` exact with `x=(0.8,0.4,0,0,0.4)` outside TH
  but `x⊗x∈TH(C5²)`. Even if completed to C1–C4, value stays θ, not below.
- Audit claim (d): single convex corner set-level rigidity false; C1–C4
  functor open, no admissible counterexample found; K̄2 minimal exact witness
  for tested wrong/asymmetric operations.

## 7. Independent certification (w5)

Anchors rechecked with no discrepancies (θ(C5)=√5, θ(C7)=3.3176672073940954…,
α ladder, G27 α=6 rank_Q(I−A)=7 θ=9). Exact hom-density identities and
multiplicativity verified; complement nonmultiplicativity exact; reflexive LP
reproduced with dual/complementarity checks; **disconnected-graph
counterexamples exact-rational falsify all sub-θ monomial LP candidates**;
monotonicity counterexamples reported. VSC recomputed (C7²=10.9367220726,
CLARABEL; tight SCS agrees); Φ_box exact rank-2/rank-10/rank-146 certificates
(`sqrt11<θ` conditional only); inertia matches w3; ESH orbit counts match and
probe values above exact θ² are solver tolerance; asymmetric-corner thresholds
verified with exact rational brackets. Discrepancy notes in
`w5_phase2_cert/outputs/phase2_audit_report.json` (lead complement-density
normalization fixed above; LP 3.5 numerical not exact rational; solver
tolerances).

## 8. Calibration summary

- α: C5=2, C7=3, C5²=5, C7²=10, C7³=33, G27=6.
- θ: C5=√5, C7=3.3176672073940954, C7²=11.0069156990, C7³=36.5172832692,
  G27=9.
- ρ2: C5=2 exact, C7=3 exact, C5²=5 exact; C7²∈[10.006281876,10.014761949];
  C7³∈[34.052169405,34.113846976].
- G27 positive control: `H_f=7`, `θ=9`; `ρ2≈6`, `θ′≈9`, `ρ_OC=9`; new
  candidates must be ≤7 to avoid domination.
- W32.3 window `y∈(7/x,√5]` for G1-tight points; any `f≤θ` pointwise gives
  `f(C7)=θ(C7)`.

## 9. Remaining blockers (`BLOCKER.md`)

1. **Need a genuinely new monotone multiplicative / closure invariant not
   θ-dominated with an exponential absolute deficit** `ρ(C7^n)≤(cθ)^n`
   infinitely often, `c<1` (Phase-1 relative-gap criterion). No such object
   found; fixed-level/local hierarchies, ESH, inertia, θ′, Φ_box closure,
   VSC closure, reflexive monomials all fail/invalid/θ-tight.
2. **Reflexive hom-density monomials:** exact no-go for all connected F≤5
   (LP opt 3.5), but open whether any finite/infinite F family gives a
   globally valid monotone monomial below θ; sub-θ finite-testbed candidates
   are invalid on disconnected graphs and nonmonotone. Likely dead.
3. **Asymmetric corner functor:** existence of C1–C4 functor with
   `C(C7)⊋TH(C7bar)`, `C(C7bar)⊊TH(C7)`, C5 tight is the open strict-branch
   target; K̄2 forcing and product constraints block natural enlargements;
   tensor-root D_k^A/B even if completed stay θ on vertex-transitive graphs.
4. **Weighted-C5 reduction** not established (Phase 0 audit); F_{θ′} P1–P4 and
   G27 gate fail; no C7 spectral point produced.
5. **ESH k=5 on C7²** not completed; no evidence it would improve θ².

**No finite-level number is claimed as a Θ(C7) bound.**
