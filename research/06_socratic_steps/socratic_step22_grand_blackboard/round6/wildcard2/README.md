# Step 22 Round 6 — seat `wildcard2` (task-26): fresh wildcard mechanisms after the no-go map

**Seat:** wildcard2 · **Date:** 2026-12-16 ~19:45 ET · **Anchor:** origin/main `40f205e` (wick) · **Write scope:** `round6/wildcard2/` only · no commits · CPU only · solver PIDs 1034847/1343045 untouched.
**Files:** `w6_probe.py`, `w6_probe_results.json`, this README.
**Corridor unchanged:** 3.258840066218353 [Lean] ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

## 0. Bottom line

- **W6-1 (live wildcard; new external spectral point).** Li (arXiv:2612.15316, 9 Dec 2026) has just introduced a new graph parameter O(G), and a Schatten-p family O_p(G), that is a point of the Li–Zuiddam entanglement-assisted asymptotic spectrum (multiplicative under ⊠, additive under ⊔, normalised O(K̄_m)=m, monotone under ≤*; the spectrum's pointwise minimum is Θ*), and upper-bounds the entanglement-assisted capacity: **Θ(C₇) ≤ Θ*(C₇) ≤ O(C₇)**. The paper proves O<ϑ for the McLaughlin graph and for the point graphs of Q⁻(5,q), and O incomparable with ϑ. **Whether O(C₇)<ϑ(C₇) is open. If yes, Θ(C₇)<ϑ(C₇) is proved outright.** This is a new admissible spectral point after the Step-20/21 “all known spectral points ≥ϑ” screen, and it is post-audit (the 15-Dec frontier audit does not contain it).
- **First test (executed; negative for the cheap witnesses).** The paper’s own Hermitian-fitting-matrix bounds (Prop. 9) evaluated on C₇: bound (17) = 5.797 (circulant F=I+cA, c=.55496) and 5.724 / 5.479 (general complex Hermitian fitting F, differential evolution) — far above ϑ=3.3177; bound (16)=min rank 5. Same on C₅ (3.847 vs √5=2.236; min rank 3). A D₇-symmetric rank-one-projection ansatz also fails its C₅ gate (2.959 vs √5). So the cheap fitting-matrix route is dead on cycles; **the live target is the full indefinite-S SDP (12)/(13), where a feasible pair with ratio <ϑ is an explicit certificate of Θ<ϑ.**
- **W6-2 (external wildcard screened; killed on arithmetic).** Meiburg’s reversible/unitary-capacity NPO (arXiv:2403.10985; IEEE TIT 2025) gives a convergent SOS upper-bound hierarchy for Θ_U∈[Θ_REV,Θ]. For C₇ its conversion theorem (Thm 11: Θ ≤ Θ_REV^{log7/(log7−logΘ_REV)}) is vacuous: at Θ_REV=Θ_lo the exponent is 2.545 and the bound is 20.22; reaching ϑ would need Θ_REV≤2.1001<Θ_lo=3.2588. **Refuted as a route for C₇** (§2).

## 1. W6-1 — the Hermitian spectral point O(G), O_p(G) (Li 2026)  [Idea / open]

```
W6-1  Hermitian/Schatten spectral point O(G), O_p(G)         State: raised (cheap witnesses dead; full SDP open)
Claim (exact):  O(G) := inf { ‖S‖_1 : S=S†, Q_g²=Q_g=Q_g†, Q_g S Q_g' = 0 (g≁g'), ‖Q_g S Q_g‖_1 ≥ 1 ∀g }
                (Li 2612.15316, eqs. (12)-(13); same feasible set with ‖·‖_p^p in (22) gives O_p, p∈[1,∞)).
                [open claim under test]  O(C₇) < ϑ(C₇) = 3.3176672073940954  (equally: some O_p(C₇) < ϑ).
Type: new spectral point (asymptotic-spectrum point; not a relaxation of α(C₇^n)).
Assumption broken: A1/A5 “the list of known spectral points is exhaustive / all known spectral points have
  f(C₇)≥ϑ”; and the Step-21 screen H22-014 (“quantum / entanglement-assisted points: no candidate, all ≥ϑ”).
  On 9 Dec 2026 Θ*(G)<ϑ(G) was disproved in general (Li); O is incomparable with ϑ (O(M)<ϑ(M), O(M̄)>ϑ(M̄)).
Nearest prior: Li (2026) arXiv:2612.15316v1 (post-audit; absent from archive). In-repo nearest: H22-014 and
  the Step-21 spectral_synth screen; Cycle15 “Schatten-p fitting F_p(G)” (a DIFFERENT object: diagonal-1
  fitting matrices, F_1=|V|, C7 values 4.2–7, never below ϑ); Haemers/fractional Haemers H_f(C7)=3.5;
  Bi–Tang conic no-go (O is NOT a conic relaxation of α, so that no-go does not apply).
Why not sealed: object is one week old; archive_search + git log have zero hits for “Hermitian fitting matrix”,
  “unitary capacity”, “reversible capacity”, “Meiburg”; “entanglement-assisted” only yields old Beigi 2010 /
  Duan–Severini–Winter 2013 θ-bound citations. O is neither 2-point Delsarte nor an SDP relaxation of α;
  it is a new point of the entanglement-assisted asymptotic spectrum: multiplicative (Prop 4), additive (Prop 6), normalised O(K̄_m)=m,
  monotone under the entanglement-assisted cohomomorphism preorder ≤* (Prop 3).
Path to Θ(C₇):  Θ(C₇) ≤ Θ*(C₇) ≤ O(C₇)   (Thm 7: Θ*≤O; entanglement assistance cannot hurt: Θ≤Θ*).
  If O(C₇)<ϑ then Θ(C₇)<ϑ immediately.  If O(C₇)=ϑ: no decision (a new spectral point equal to θ).
  If O(C₇)>ϑ: O gives nothing new on C₇ (but is a spectral-point datum, and O_p may still help).
First test (executed; script `w6_probe.py` → `w6_probe_results.json`):
  (a) Prop. 9 (17): O(G) ≤ max_g (|F|)_{g,g} · Tr|F|^{1/2} for every Hermitian fitting matrix F (F_gg=1, F_gg'=0
      on non-edges).  C7, circulant F=I+cA: min over c of (1/7)(Σ|1+cλ_j|)(Σ√|1+cλ_j|) = 5.79729 at c=.55495
      (120k grid; bounded local min 6.1961 at c=−.5).  General complex Hermitian fitting F (14 real edge
      weights, differential evolution): 5.7240 (seed 1) and 5.4788 (seed 0, maxiter 500) — all ≫ ϑ=3.317667.
      Prop. 9 (16): O(G) ≤ rank(F); min rank over c = 5 (c=.554958, 2.246980, −.801938), 6 at c=−.5 → ≥5>ϑ.
      C5 control: (17) min 3.84662 (c=.618034) vs √5=2.23607; min rank 3.  The bound (17) is not tight on
      even C5 ⇒ Hermitian-fitting-matrix bounds are weak for cycle graphs.  [Numerical]
  (b) D₇-symmetric rank-one-projection ansatz: Q_g=U^g(vv†)U^{-g}, S circulant Hermitian (indefinite); for
      each Fourier weight p=|F†v|² solve an LP over the 7 Fourier eigenvalues s, then NM over p:
      C7 best 4.78857, C5 best 2.95910 (θ(C5)=2.23607).  Fails its own C5 gate ⇒ ansatz too weak; killed.
  (c) Verdict: cheap witnesses negative. Live object = the full nonconvex SDP (12)/(13).  A feasible pair
      (S,{Q_g}) with ratio <ϑ is a *certificate* (an infimum); rational arithmetic can make it rigorous.
Calibration:
  G1 (C5): O(C5) ≥ Θ*(C5) ≥ Θ(C5)=√5 and O(C5) ≤ ϑ₂(C5) (Rényi-2 theta ≥ ϑ=√5). O(C5)=√5 is not known;
      the use here does NOT need G1-tightness (every spectral point has f(C7)≥Θ(C7); any f(C7)<ϑ wins).
  W32.3: for every spectral point f, f(C7)f(C7̄)≥7 (diagonal 7-clique in C7⊠C7̄); so O(C7)<ϑ ⇒
      O(C7̄)>7/ϑ=2.109916264 (necessary consistency check; ϑ(C7̄)=7/ϑ; window (7/ϑ,√5]=(2.109916,2.236068]).
  G27: no calibration from (17): F=I+cA over the G27 SRG spectrum (10,1^20,−5^6) gives min 23.64 ≫ 9=ϑ(G27).
  G0: n/a — O is a sound upper bound (not a relaxation); no random-set ghost can violate it.
Kill condition: (i) a proof O(G)≥ϑ(G) for cycles (or for vertex-transitive G); (ii) a certified computation
  O(C7)=ϑ, or O_p(C7)≥ϑ for all p≥1 (Prop 18: liminf_{p→∞} O_p ≥ ϑ; the rank analogue recovers the complex fractional Haemers bound); (iii) the full
  SDP attaining only the PSD (ϑ₂) value while ϑ₂(C7)≥ϑ.  Conversely a feasible (S,Q) with ratio <ϑ is a
  proof of Θ(C7)<ϑ (the goal) — this is the decisive test, not merely an upper-bound improvement.
Next test: feasibility search for (S,{Q_g}) with Hermitian 7×7 S and seven projections of rank ≥2, NOT
  assumed symmetric.  For fixed Q the S-problem is an SDP: min Tr(P)+Tr(N), S=P−N, P,N⪰0, Q_g S Q_g'=0,
  ∃W_g: [[I,W_g],[W_g†,I]]⪰0, <W_g,Q_g S Q_g>≥1 (dual trace-norm form).  Alternate over Q (or use a
  manifold optimizer).  Small matrices (7×7), CPU only.  A negative at random Q is not a kill.
```

## 2. W6-2 — Meiburg reversible/unitary-capacity NPO (screened, **REFUTED as a C₇ route**)  [Refuted]

Source: A. Meiburg, “Bounding the graph capacity with quantum mechanics and finite automata”, arXiv:2403.10985 (Mar 2024); IEEE Trans. Inf. Theory **71**(5), 2025. 0 archive hits (“Meiburg”); not in the external audits.
Mechanism: reversible DFAs (subpermutation matrices T_g; growth rate λ_max(ΣT_g)) define Θ_REV(G)∈[α,Θ]; the Kondacs–Watrous unitary capacity obeys Θ_REV ≤ Θ_U ≤ Θ (Thms 12,13); a tensor-product NPO has value Θ_U, and the SOS/NPA hierarchy gives convergent upper bounds on its commuting-operator value (≥Θ_U≥Θ_REV).  Thm 11 converts: Θ(G) ≤ Θ_REV(G)^{log|G|/(log|G|−logΘ_REV(G))}.  Calibration: Θ_REV(C₅)=√5 (Thm 14); Θ_REV(C₇)≥√10 (Thm 15, 5-state reversible DFA).  This is a new parameter and a new hierarchy — neither a Delsarte nor an SDP relaxation of α (breaks A8).
**Kill (arithmetic, [Refuted] as route).**  ln7=1.945910, lnϑ=1.199262, lnΘ_lo=1.181372 (Θ_lo=3.2588407547).
  • at Θ_REV=Θ_lo: exponent ln7/(ln7−lnΘ_lo)=2.54521 → Thm-11 bound = **20.2233**;
  • at Θ_REV=ϑ: bound = **22.7715**;
  • to get the Thm-11 bound ≤ϑ one needs Θ_REV ≤ **2.10009** < Θ_lo (impossible since Θ_REV≥Θ≥Θ_lo).
  • an SOS bound u bounds the commuting value ≥Θ_U (not Θ); Θ_U≤Θ so it does not upper-bound Θ; and u≥Θ_U≥Θ_REV≥Θ_lo, far above 2.1001.
  ⇒ Theorem 11 is exponentially lossy at |G|=7.  The route needs the unproved extra assertion Θ_U=Θ (the paper’s Thms 12–13 only give the sandwich); not pursued.  (It is unrelated to the record’s NonPerronBarrier: that is about finite-state *attainment* of ϑ, not this upper-bound route.)

## 3. Other candidates checked and not opened

- **Non-Shannon information inequalities / Ingleton / Copy Lemma** — already sealed: Stage 36 Thm T3-3 (h_MDS saturates all Shannon, Zhang–Yeung, Ingleton, Copy-Lemma cones; archive hits). Not reopened.
- **Topological (independence complex, equivariant cohomology, persistence)** — Stage 17/18 and the 2025 path-homology paper (Ren, 2504.15126) give no upper bound beyond θ; the record’s topological doors are closed. Not reopened.
- **Higher-order Delsarte dual LPs** (Coregliano–Jeronimo–Jones–Linial–Loyfer, arXiv:2501.04854, ITCS 2026) — already in `coding_hierarchy`’s reading list; a linear-code hierarchy (lifting/completeness), no nonlinear C₇ instantiation. Not a new wildcard.
- **Shannon capacity of graph powers** (Abiad–Dalfó–Fiol, arXiv:2510.16151, IEEE TIT 72(1) 2026) — *ordinary* graph powers G^k (ratio-type ⇒ Hoffman=θ for powers; rank-type); no lever on C₇^⊠n. **Advances in the Shannon capacity of graphs** (2509.24600; q-Kneser, tadpoles) — no C₇.
- **Quantum no-signalling SDP bounds** (arXiv:2610.21071) and zero-error list decoding (2026) — no evaluated C₇ lever in the time available.
- **Entanglement-assisted capacity sub-question:** after Li 2026, “is Θ*(C₇)<ϑ(C₇)?” is now a legitimate open question (Θ(C₇)≤Θ*(C₇)≤ϑ). W6-1’s O is the only bound on Θ* we can evaluate; O(C₇)<ϑ would settle it.

## 4. Novelty / search record (2026-12-16, wick)

- `scripts/archive_search.py`: “Hermitian fitting matrix”, “entanglement-assisted Shannon capacity”, “unitary capacity”, “reversible capacity”, “Meiburg”, “quantum finite automata”, “automata capacity NPO”, “Schatten norm upper bound”. Relevant hits: only old Beigi 2010 / Duan–Severini–Winter 2013 (θ upper-bounds Θ*) and Cycle15 Schatten-p fitting F_p(G) (different object, see above); zero hits for O(G)/Li/Meiburg/reversible capacity.
- `git log --all --grep=…` for the above terms: no commits.
- Web: arXiv:2612.15316v1 (9 Dec 2026) full text fetched to wick `/tmp/li2026.txt` (definition eq. (12)-(13) p.8, Prop. 9 p.13, Thm 10 p.15, O_p §V, Prop 18); arXiv:2403.10985v1 (Meiburg) to `/tmp/meiburg2403.txt` (Thms 11–15). Li is dated 9 Dec 2026 and the Step-22 audit (15 Dec) does not include it.
- Assumption-ledger suggestion: add **A19** “all known spectral points have f(C₇)≥ϑ” is now known false *in general* (Li 2026); C₇ itself untested for O. H22-014 (“quantum points all ≥ϑ”) is superseded by O (and by the EA-spectrum continuum 2610.20775 which the Step-21 screen put at ≥ϑ because Θ*=θ was then conjectured).
- No commits; nothing written outside `round6/wildcard2/` (scratch only in `/tmp` on wick).

## 5. Files

| file | content |
|---|---|
| `w6_probe.py` | θ(C5), θ(C7), Prop-9 (16)/(17) scans on C7/C5/G27, general Hermitian fitting DE, Meiburg Thm-11 arithmetic, W32.3 constants |
| `w6_probe_results.json` | all numbers quoted above (+ seed-0 DE best, symmetric rank-one ansatz numbers) |
| `README.md` | this file |
