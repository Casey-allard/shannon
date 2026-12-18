# Step 19 Blackboard: Literature Scout, Round 1

**Lens:** what the outside world knows that this archive has not yet used.
**Date of sweep:** 2026-12-15. I used web/arXiv search with plain mathematical queries only.
**Status:** Nothing here claims a new bound. Every external number below is a third-party claim, cited with its source and date. I did not re-verify the public certificates.

---

## 0. Bottom line

1. **No public lower bound exceeds the repo's C23 value (3.2588407547461085).** The best public value is Kawane, 12 Dec 2026, at about 3.2588407477593. That is about 7.0e-9 below C23. The repo's own mixed700 value (3.258840750512…, 10 Dec) also beats every public entry.
2. **No public classical upper bound on Θ(C₇) is below ϑ(C₇).** The best upper bound is still Lovász (1979): 3.3176672073940954. Tao's catalogue lists only Shannon's 7/2 and Lovász.
3. **The archive's 2026-12-13 sweep already covered almost all 2024–2026 dual-side literature.** That sweep is `research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/LIBRARY_INDEX.md` (21 papers). It includes Yinan Li's O_p (9 Dec 2026), Vrana–Zuiddam, de Boer–Buys–Zuiddam, Alman–Li–Pratt, Petz–Rényi ϑ_α, BPZ, Gao, Tandon and Itty et al.
4. **What remains unused:**
   - one classical tool that was cited but never applied: the Hu–Tamo–Shayevitz LP-closure of minrank (minrk*_F);
   - one class of evaluations never run: rank-type spectral points on the non-vertex-transitive frame graphs G₆₇₈ / G₇₁₀ / G_bridge900;
   - two public donor libraries that postdate the mixed700 selection that produced C23: Kawane (12 Dec) and Feng (7 Dec).

---

## 1. Current public bounds on Θ(C₇), with sources and dates

Source for the table: Tao et al., *Optimization constants*, entry 9a, https://teorth.github.io/optimizationproblems/constants/9a.html, fetched 2026-12-15. An asterisk means the entry is pending second-party verification there.

| Value | Who / where | Date |
|---|---|---|
| 367^{1/5} ≈ 3.257872 | Polak–Schrijver, IPL 143 (2019); arXiv 1808.07438 | 2018 |
| 134753^{1/10} > 3.258020 | Itty–Rosin–Carstensen–Reichman, arXiv 2607.21517 (LLM-assisted search) | 23 Jul 2026 (v2 30 Jul) |
| 3.258789153908… | Yu Gao, arXiv 2607.27869 (binary recursive product) | 30 Jul 2026 |
| 3.258805369885… | Buys–Polak–Zuiddam, arXiv 2607.29681 (Lean-verified; S3b/K4a rules) | Jul/Aug 2026 |
| 3.25883262… | Tandon, arXiv 2608.30273 (heterogeneous Gao/BPZ) | 31 Aug 2026 |
| 3.258838705444608…* | L. Tang (d = 680) | 30 Oct 2026 |
| > 3.25883916095583…* | Röhrig (d = 680, seven-instruction certificate) | 24 Nov 2026 |
| 3.2588405876641976…* | E. Inan, github emirhaninan/shannon-capacity-c7 (d = 700; Zenodo 10.5281/zenodo.24517880) | 2026 |
| > 3.258840600867091819* | k4its1t, "Coordinated edits of rectangle codes" | 26 Nov 2026 |
| (3.258840604877847172…) | k4its1t continuation (repo only, not in Tao's table) | Dec 2026 |
| > 3.258840740007218172…* | LVfa, github LVfa/c7-shannon-capacity (22,001 rectangles, Lean 4.32.2) | 28 Nov 2026 |
| > 3.258840743626256307…* | Z. Sparks (falsIF.ai) | 3 Dec 2026 |
| > 3.258840745092082977…* | A. LaVerdi (25 physical factors) | 6 Dec 2026 |
| > 3.258840745097657012…* | Kairui Feng (182 two-coordinate side-book edits on LaVerdi) | 7 Dec 2026 |
| > 3.258840746644975107…* | Sparks X002 ("conditional physical fragmentation") | 7 Dec 2026 |
| **> 3.258840747759329015…*** | **R. R. Kawane, Zenodo 10.5281/zenodo.25129482** ("joint multi-row unified-MWIS factor refinement", 324 physical factors, +1,234 side rows) | **12 Dec 2026** |
| *Repo C23* | *3.2588407547461085 (audited, 500,650,591 pairs)* | — |

**Flag:** nothing public exceeds C23. C23 sits above Kawane by about 7.0e-9.

**Upper bounds:**
- ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) (Lovász 1979) is still the best.
- Rank-type bounds are all worse on C₇:
  - minrank: 4;
  - fractional Haemers over any field: 7/2 (Bukh–Cox, arXiv 1802.00476, IEEE-IT 2019);
  - tracial Haemers: 7/2 (arXiv 2107.02567);
  - Yinan Li's O_p: locks at 3.5 numerically, per the archive's stage37 Fork F-O.

**New quantum fact (9 Dec 2026, Yinan Li, arXiv 2612.15316):**
- Θ*(G) < ϑ(G) for the McLaughlin graph and for Q⁻(5,q), q ≥ 3.
- Θ* is strictly supermultiplicative.
- O and ϑ are incomparable.
- None of this touches the classical Θ(C₇).

---

## 2. Prior-art classification of the ~10 most relevant external ideas

**Key:**
- (i) already used in the archive;
- (ii) known externally but never applied here;
- (iii) new to the archive.

| # | External idea (source) | Class | Archive evidence and what happened |
|---|---|---|---|
| 1 | Yinan Li O(G), O_p(G): trace/Schatten norm of Hermitian S with Q_g S Q_g' = 0 (arXiv 2612.15316, 9 Dec 2026) | **(i)** | `research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/01_YINAN_LI_OP_AND_SPECTRUM_INTERPOLATION.md` L44–63. Extended to p ∈ (0,1) (Thm 37-E1). Locks at H_f^ℂ: 2.5 on C₅, **3.5 on C₇**, 7/3 on C̄₇. PSD part = ϑ_{1+1/p} (Thm 37-E4). **Never evaluated on G₆₇₈ / G₇₁₀** → see Import A2. |
| 2 | Vrana probabilistic refinement and interpolation F_λ = (1−λ)F₀ + λF₁ (arXiv 1903.01857); Vrana–Zuiddam connectedness (arXiv 2611.34664) | **(i)** | `research/05_exact_theta_stages/stage34_k2_hoc_spectral/beat2/BEAT2_ADVERSARIAL_REPAIR.md` L106–115 (Thm 34-T2.1(1), "convexity on VT graphs", PASS); `research/01_spectral_and_upper_atlas/c7_new_math/cycle8,9,23/banach/*`. **Diagnostic** (re-derived from Vrana §3): F(G,·) is concave and Aut(G)-invariant, so the uniform P maximises every refinement on a vertex-transitive G. Hence every point in the convex hull of known spectral points has value Π fᵢ(C₇)^{λᵢ} ≥ ϑ(C₇) on C₇. Vrana's "h < min(f,g)" witness is a *join* of non-transitive pieces (his Prop 4.5). A C₇ win therefore needs a spectral point **outside** the hull. |
| 3 | Asymptotic spectrum distance and graph limits (de Boer–Buys–Zuiddam, arXiv 2404.16763) | **(i)** | `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md` L171–175 (Escape C); stage37 library. |
| 4 | Fractional / tracial Haemers on odd cycles: H_f^F(C_{2k+1}) = k + 1/2 for every field (Bukh–Cox; arXiv 2107.02567) | **(i)** | `research/01_spectral_and_upper_atlas/c7_new_math/cycle21/algebra/cycle21_algebra.md` L9–10 (Thm A21.1); `ShannonC7/StructuralBounds.lean` `FracHaemersRep`. |
| 5 | **Hu–Tamo–Shayevitz LP closure** f*(G) = min Σ_S q(S) f(G[S]) over fractional covers by induced subgraphs. If f is submultiplicative and f ≥ α, then Θ ≤ f* ≤ f (Thm 4). For f = minrk_F it can beat both ϑ and minrk (arXiv 1804.05529, SIAM J. DM 32 (2018) 2229–2241). | **(ii)** | Cited only as bibliography entry 32 at `docs/archive/7-Cycle_Shannon_Capacity_Formalization.md:868`. The "minrk star" / "subgraph cover LP" searches return nothing that applies it. **Never applied to any graph here.** → Import A1. |
| 6 | Rank-type spectral points (H_f^F, H_f^ℂ, O_1) evaluated on **non-vertex-transitive** frame graphs | **(ii)** | Every archive evaluation is on C₇, C̄₇, C₅, C₇^{⊠2} or the calibration graphs. The search "fractional Haemers G710" hits only the C₇ / Lean structures. The brief itself says "never tried: any upper bound on Θ(G) for these graphs other than ϑ". → Import A2. |
| 7 | Guruswami–Riazanov polynomial method for linear capacity (arXiv 2009.05685) | **(i)** | `research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/fourier/gen4_phase_d.md` L12–29 (Θ_lin(C_p^c) = p^{2/(p−1)}); gen2 Θ_lin(C₇) track; Step 18 continuous-torus lattice ceiling. |
| 8 | Public d = 700 donor libraries newer than mixed700: Kawane 12 Dec (324 physical factors, 1,234 side rows, books 3–9); Feng 7 Dec (182 two-coordinate edits in widths 7–9) | **(ii)** | `research/05_exact_theta_stages/stage26_theta_c7/primal/mixed700/README.md` L3–7, L78: C23/mixed700 selected rows from **Ahmed (4 Dec) + Sparks X002 (7 Dec)** only. The comparison ran on 10 Dec. "Kawane" and "Feng" have 0 hits in the archive. → Import B. |
| 9 | Schrijver's ϑ′ need **not** upper-bound Θ (arXiv 2505.07778, 2025) | **(ii)**, calibration only | Bibliography only (`docs/archive/7-Cycle_…Formalization.md:867`). On non-VT graphs (G₇₁₀, G_bridge900) never quote ϑ′ as a capacity ceiling; use ϑ itself. |
| 10 | Lexicographic-product bounds via ϑ and H_f (arXiv 2608.06573) | **(ii)**, low relevance | 1 archive mention. It only gives Θ(G∘H) relations, with no strong-product content for C₇^{⊠n}. Skip. |
| 11 | LLM / AlphaEvolve-style constructive search (Itty et al.; arXiv 2506.13131) | **(i)** | stage37 library; the archive's many CP-SAT and tabu campaigns. |
| 12 | Lovász pentagon-square / port coupling in G² | **(i)** | `research/02_discovery_stages/stage20/cycle1/wedge_c_c1.md` L94–112 (Thm C2.1, "Quadratic Port-Gain & ϑ-vs-Θ Port-Coupling Trap"). |

**Net result:** the dual side for C₇^{⊠n} itself has no unused external tool. Every 2026 upper-bound technique is already in the archive, and each one lands at ≥ 3.5 or ≥ ϑ on C₇. The live external imports all target the **frame graphs** (P1 line) or **record bookkeeping**.

---

## 3. Imports in class (ii)/(iii): concrete sketches

### Import A1: Hu–Tamo–Shayevitz minrk*_F on G₆₇₈ / G₇₁₀ / G_bridge900

**Statement (HTS Thm 4).** For any field F,

  Θ(G) ≤ minrk*_F(G) := min{ Σ_S q(S)·minrk_F(G[S]) : q ≥ 0, Σ_{S∋x} q(S) ≥ 1 ∀x }.

The equivalent dual is max Σ_x w(x) subject to w(S) ≤ minrk_F(G[S]) for all S. Two properties matter here:
- minrk*_F ≤ min(minrk_F, χ̄_f), by HTS Prop 4.1 and the trivial cover;
- minrk*_F is additive on disjoint unions (HTS Prop 4.3).

**Why it targets the frame graphs.**
- G₇₁₀ = 32K₁ ⊔ G₆₇₈, so minrk*(G₇₁₀) = 32 + minrk*(G₆₇₈).
- Killing the P1 line over this vertex set at the C23 rate only needs **minrk*_F(G₆₇₈) < 335.5485**. That is the 367.5485 threshold minus 32. It does **not** need Track H's exact minrk = 335.
- The LP glues *local* minrank certificates, such as port neighbourhoods and bipartite blocks, into a global bound. Integer minrank cannot do that.

**Lemma (proved here; rules out the cheap version).** For f = ϑ, and likewise for χ̄_f, the closure gives nothing: f* = f.
- *Proof:* ϑ(G,w) is a maximum of functionals linear in w. So it is convex, positively homogeneous and monotone. Then ϑ(G) = ϑ(G,𝟙) ≤ ϑ(G, Σ q(S)𝟙_S) ≤ Σ q(S) ϑ(G,𝟙_S) = Σ q(S) ϑ(G[S]).
- *Consequence:* any gain must come from pieces S where **minrk_F(G[S]) < ϑ(G[S])**, i.e. Haemers-favourable local pieces.

**Pentagon-blindness pre-check (literature-driven; run first).**
- On every odd cycle, every rank-type point equals k + ½: Bukh–Cox (H_f^F), tracial Haemers, and Li's O_p (archive Fork F-O). On C₅ these give 2.5 > √5 = Θ(C₅).
- The brief says every odd cycle through a port is a C₅.
- So if G₆₇₈'s ϑ-excess (+1.54) is "pentagonal", every rank-type bound, minrk*_F included, will sit at or above χ̄_f near the ports and cannot reach 335.5485.

**First computation (cheap, exact):**
1. Build the **port closure** K = ports ∪ the vertices of all induced C₅ through ports ∪ their matched partners.
2. Compute ϑ(G[K]), χ̄_f(G[K]) (LP, HiGHS + exact rational check), and minrk_F(G[K]) for F ∈ {F₂, F₃, F₅, F₇} by SAT over small pieces.
3. Decision:
   - If ϑ(G[K]) < χ̄_f(G[K]) ≤ every minrk_F of every piece containing a port, then **no rank-type bound can seal G₇₁₀**. That is a negative prediction for Track H, and it should be filed before Track H's large runs finish.
   - Otherwise, run column generation on the dual LP. The separation oracle tries induced subgraphs of radius ≤ 2 around ports and verifies minrank by SAT with an LRAT/CaDiCaL proof. Target: a primal cover with total < 335.5485.

**Calibrations:**
- G1: minrk* is ≥ n/2 on Cₙ (HTS Ex. 2), so it cannot over-kill C₅^{⊠2m}.
- Haemers G₂₇: minrk = 7 ≤ minrk* gives ≤ 7 < 9 (positive control passes trivially).

### Import A2: continuous rank-type spectral points on the frame graphs

H_f^F (Bukh–Cox), H_f^ℂ, and Li's O_1 (O_p, p<1, if Thm 37-E1 is accepted) are genuine spectral points.

**Consequences:**
- f(G₇₁₀) = 32 + f(G₆₇₈) exactly, by additivity and normalisation.
- Any f with f(G₆₇₈) < 335.5485 gives Θ(G₇₁₀) < 367.5485 and seals P1 over this vertex set at every power.
- These relaxations can be **strictly smaller** than integer minrank, because H_f ≤ minrk* (Bukh–Cox). They are also continuous, so Track H's integrality obstruction ("a permutation P equals a clique cover") does not apply.

**First computation:**
- Li's Prop 9 gives a closed-form upper bound from any unit-diagonal Hermitian fitting matrix F:
  O(G) ≤ max_g (|F|^{1/2})_{gg} · Tr|F|^{1/2}.
- Seed F with Track H's best real/complex fitting matrices on G₆₇₈ and evaluate the bound. It costs only one eigendecomposition of a 678×678 matrix.
- Then locally optimise the complex entries on the port edges only (≤ ~100 parameters).
- Report against 335.5485.
- The same pentagon-blindness caveat applies (O_p → 2.5 on C₅).

### Import B: Kawane and Feng donor books into the mixed700 selector

**Facts:**
- C23 / mixed700 is a row-selection over two donor libraries (Ahmed, Sparks X002) on the shared LVfa terminal layout.
- Kawane (12 Dec) strictly improves on X002 with 324 physical five-coordinate factors and 1,234 extra side rows across books 3–9.
- Feng adds 182 two-coordinate edits in widths 7–9 on the LaVerdi lineage.
- Neither library was in the donor pool (archive hits: 0).

**First computation:**
1. Pin the Zenodo certificate (SHA-256 `349bffd2…b9c7`) and Feng's commit `0cc9ad59…`.
2. Add both as donor libraries 3 and 4 to the existing mask selector (`primal/mixed700`).
3. Re-solve the per-width MWIS.
4. Verify any result with the two zero-shared-code pair checkers.

**Honest framing:** this is record bookkeeping at d = 700, not a mechanism. The expected gain is of order 1e-9 (the ladder steps between public entries are 1e-9 to 1e-8). It is cheap and deterministic. Any result above C23 is a new audited record and not a sub-C23 trophy.

---

## 4. Ideas checked and parked (class (i)), with the reason

- **O_p on C₇:** locks at 3.5 (stage37 F-O). Li's own lower bound lim inf_{p→∞} O_p ≥ ϑ also blocks it.
- **Vrana interpolation:** cannot beat ϑ on any vertex-transitive graph where ϑ is already the minimum of the known points (see the diagnostic in §2 row 2).
- **Quantum / entanglement-assisted:** Θ* bounds only weaken toward Θ; α*(C₇²) = 10 is already archived (stage13).
- **Complement route:** Θ(C₇)·Θ(C̄₇) ≤ Θ(C₇ ⊠ C̄₇) = 7. A lower bound L on Θ(C̄₇) gives only Θ(C₇) ≤ 7/L, and that is ≥ ϑ(C₇) for every admissible L ≤ ϑ(C̄₇). This is structurally useless; it is already encoded in W32.3.

---

## 5. Public sources used

- https://teorth.github.io/optimizationproblems/constants/9a.html
- https://arxiv.org/abs/2612.15316
- https://arxiv.org/abs/1804.05529
- https://arxiv.org/abs/1903.01857
- https://arxiv.org/abs/2607.21517
- https://arxiv.org/abs/2607.29681
- https://arxiv.org/abs/2608.30273
- https://arxiv.org/abs/2404.16763
- https://arxiv.org/abs/1802.00476
- https://arxiv.org/abs/2506.14654
- https://github.com/LVfa/c7-shannon-capacity
- https://github.com/emirhaninan/shannon-capacity-c7
- https://github.com/k4its1t/c7-shannon-capacity-certificates
- https://doi.org/10.5281/zenodo.25129482
